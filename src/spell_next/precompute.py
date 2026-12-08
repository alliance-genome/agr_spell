"""Precompute single-gene SPELL results for every gene at once.

Equivalent to calling ``search(compendium, [gene])`` for each gene, but organised by
dataset: each dataset's correlations of a block of query genes with every gene are computed
once and added up, instead of searching gene by gene. The second pass (dataset weights from
the query gene plus its top two hits) is vectorised over all genes per dataset. Genes with
fewer than 3 usable datasets, where Spell++ switches to equal weights, are delegated to
``search`` itself.

A single-gene result only involves the datasets that measure the query gene and the genes
measured in them, so datasets that share no genes with each other (WormBase's species) are
precomputed group by group; memory grows with a block of query genes times the group's genes,
not with genes x genes.
"""
import math
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager

import numpy as np

from spell_next.compendium import Compendium
from spell_next.search import MIN_CONDITIONS, centre_rows, search

FISHER_LIMIT = 0.999999


def zscore2(r, z_mean, z_std):
    """ZSCORE2 of correlations (as spell_next.search.zscore2, float64); NaN stays NaN."""
    r = np.clip(r, -FISHER_LIMIT, FISHER_LIMIT)
    with np.errstate(invalid='ignore', divide='ignore'):
        z = (0.5 * np.log((1 + r) / (1 - r)) - z_mean) / z_std
        return np.where(np.isnan(z), np.nan, np.where(z < 1, 0.0, z * z))


def gene_variances(values):
    """Population variance of each row over its present values (NaN if none)."""
    present = ~np.isnan(values)
    n = present.sum(axis=1)
    x = np.where(present, values, 0.0)
    with np.errstate(invalid='ignore', divide='ignore'):
        mean = x.sum(axis=1) / n
        dev = np.where(present, values - mean[:, None], 0.0)
        var = (dev * dev).sum(axis=1) / n
    var[n == 0] = np.nan
    return var


def pair_pearson(a, b):
    """Row-wise Pearson correlation of a[i] with b[i], using pairwise-complete conditions."""
    valid = ~np.isnan(a) & ~np.isnan(b)
    n = valid.sum(axis=1)
    x, y = np.where(valid, a, 0.0), np.where(valid, b, 0.0)
    sx, sy = x.sum(axis=1), y.sum(axis=1)
    with np.errstate(invalid='ignore', divide='ignore'):
        r = ((x * y).sum(axis=1) - sx * sy / n) / np.sqrt(
            ((x * x).sum(axis=1) - sx * sx / n) * ((y * y).sum(axis=1) - sy * sy / n))
    r = np.clip(r, -1.0, 1.0)
    r[n < 3] = np.nan
    return r


_comp = None


def _init(npz_path):
    global _comp
    _comp = Compendium.load(npz_path)


@contextmanager
def _pool(comp, npz_path, workers):
    """Worker pool with the compendium in every worker.

    Where fork is available the workers inherit the caller's compendium, so its arrays are shared
    (copy-on-write, and only read) instead of each worker loading its own copy from npz_path.
    """
    global _comp
    if 'fork' not in multiprocessing.get_all_start_methods():
        with ProcessPoolExecutor(workers, initializer=_init, initargs=(npz_path,)) as pool:
            yield pool
        return
    _comp = comp
    try:
        with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context('fork')) as pool:
            yield pool
    finally:
        _comp = None


QUERY_BLOCK = 256      # query genes per pass-1 task


def gene_groups(comp):
    """Datasets grouped so that no two groups share a gene, with each group's genes, largest first.

    Returns [(gene indices (sorted), dataset indices)]; genes no dataset measures are in no group.
    """
    parent = list(range(len(comp.datasets)))

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    owner = np.full(len(comp.gene_ids), -1)          # a dataset measuring each gene (the last seen)
    for k, ds in enumerate(comp.datasets):
        gi = np.asarray(ds.gene_index)
        for other in np.unique(owner[gi]):
            if other >= 0:
                parent[find(int(other))] = find(k)
        owner[gi] = k
    root = np.array([find(k) for k in range(len(comp.datasets))])
    gene_root = np.where(owner >= 0, root[np.maximum(owner, 0)], -1)
    groups = [(np.nonzero(gene_root == r)[0], [int(k) for k in np.nonzero(root == r)[0]]) for r in np.unique(root)]
    return sorted(groups, key=lambda g: (-len(g[0]), g[1][0]))


def block_pearson(values, rows, irregular=False):
    """Pearson correlation of the given rows with every row, using pairwise-complete conditions, as
    qc.pairwise_pearson. Pairs of rows with no missing values (most of them) take one matrix product of
    standardized rows; the others use the pairwise-complete formula. Returns a len(rows) x n matrix.

    With irregular, also returns the positions (in rows) of query rows and the rows (columns) that may
    have NaN correlations: rows with missing values, and constant rows; every other pair has one.
    """
    mask = ~np.isnan(values)
    complete = mask.all(axis=1)
    x = np.where(mask, centre_rows(values), 0.0)
    with np.errstate(invalid='ignore', divide='ignore'):
        norm = np.sqrt((x * x).sum(axis=1))
        zs = np.where(complete & (norm > 0), 1.0, np.nan)[:, None] * x / norm[:, None]
    zs[~complete] = 0.0
    r = zs[rows] @ zs.T
    r[:, complete & ~(norm > 0)] = np.nan                       # constant rows: no correlation
    r[~(norm[rows] > 0) & complete[rows]] = np.nan
    np.clip(r, -1.0, 1.0, out=r)
    incomplete = np.nonzero(~complete)[0]
    q_inc = np.nonzero(~complete[rows])[0]
    if len(q_inc):                                              # incomplete query rows, against every row
        r[q_inc] = _general_pearson(x, mask, rows[q_inc], slice(None))
    if len(incomplete):                                         # every query row against incomplete rows
        r[:, incomplete] = _general_pearson(x, mask, rows, incomplete)
    if irregular:
        return r, q_inc, np.nonzero(~complete | ~(norm > 0))[0]
    return r


def _general_pearson(x, mask, rows, cols):
    """qc.pairwise_pearson's formula on centred values x (0 where missing) for rows x cols."""
    m = mask.astype(np.float64)
    mi, xi, mc, xc = m[rows], x[rows], m[cols], x[cols]
    n = mi @ mc.T
    sx, sy = xi @ mc.T, mi @ xc.T
    sxx, syy, sxy = (xi * xi) @ mc.T, mi @ (xc * xc).T, xi @ xc.T
    with np.errstate(divide='ignore', invalid='ignore'):
        r = (sxy - sx * sy / n) / np.sqrt((sxx - sx * sx / n) * (syy - sy * sy / n))
    r[n < 3] = np.nan
    return np.clip(r, -1.0, 1.0)


def _local_index(genes):
    """Compendium gene index -> index within the group's genes (-1 outside the group)."""
    loc = np.full(len(_comp.gene_ids), -1)
    loc[genes] = np.arange(len(genes))
    return loc


def _pass1(args):
    """Top hits of query genes [q0, q1) of a group: summed ZSCORE2 over datasets, masked where fewer
    datasets than the gene's threshold contributed, ranked as search ranks the whole compendium.

    Returns (q0, compendium gene indices, scores), each (q1 - q0) x keep. Ties go to the lower gene
    index as in search's stable sort; genes outside the group score 0 for these queries, so they fill
    the ranking after the group's positive scores, merged by index with the group's zero scores.

    Most ZSCORE2 scores are 0 (z < 1), so only correlations at or above the one that gives z = 1 (less
    a margin) are scored and added. The datasets contributing to each pair are counted as the datasets
    measuring both genes (one matrix product), less the pairs whose correlation is undefined, which can
    only involve rows with missing values or constant rows.
    """
    genes, ds_indices, q0, q1, threshold, outside, keep = args
    loc = _local_index(genes)
    m, b = len(genes), q1 - q0
    total = np.zeros((m, b))                    # transposed: genes x query genes
    undefined = np.zeros((m, b), dtype=np.int32)
    in_query = np.zeros((b, len(ds_indices)))   # query gene is a (varying) row of the dataset
    in_target = np.zeros((len(ds_indices), m))  # gene is a row of the dataset
    for j, k in enumerate(ds_indices):
        ds = _comp.datasets[k]
        if ds.num_conds < MIN_CONDITIONS:
            continue
        lg = loc[np.asarray(ds.gene_index)]
        rows = np.nonzero((lg >= q0) & (lg < q1) & (gene_variances(ds.values) > 0))[0]
        if not len(rows):
            continue
        cols = lg[rows] - q0
        if not ds.z_std > 0:                    # unusable z statistics: score every pair (all NaN or odd)
            z2 = zscore2(block_pearson(ds.values, rows), ds.z_mean, ds.z_std)
            ok = ~np.isnan(z2)
            idx = np.ix_(lg, cols)
            total[idx] += np.where(ok, z2, 0.0).T
            undefined[idx] += ~ok.T
            in_query[cols, j] = 1.0
            in_target[j, lg] = 1.0
            continue
        r, q_odd, t_odd = block_pearson(ds.values, rows, irregular=True)
        in_query[cols, j] = 1.0
        in_target[j, lg] = 1.0
        if len(q_odd):
            undefined[np.ix_(lg, cols[q_odd])] += np.isnan(r[q_odd]).T
        if len(t_odd):
            others = np.setdiff1d(np.arange(len(rows)), q_odd)
            undefined[np.ix_(lg[t_odd], cols[others])] += np.isnan(r[np.ix_(others, t_odd)]).T
        cut = math.tanh(min(ds.z_mean + ds.z_std, 20.0)) - 1e-9
        qi, ti = np.nonzero(r >= min(cut, FISHER_LIMIT - 1e-9))
        z2 = zscore2(r[qi, ti], ds.z_mean, ds.z_std)
        hit = z2 > 0
        total[lg[ti[hit]], cols[qi[hit]]] += z2[hit]
    used = np.rint(in_target.T @ in_query.T).astype(np.int32) - undefined
    scores = total.T / 100
    del total, undefined
    scores[used.T < threshold[:, None]] = 0.0
    del used
    top_idx = np.empty((b, keep), dtype=np.int64)
    top_scores = np.zeros((b, keep))
    for i in range(b):
        row = scores[i]
        order = np.argsort(-row, kind='stable')[:keep]
        npos = int((row[order] > 0).sum())
        top_idx[i, :npos] = genes[order[:npos]]
        top_scores[i, :npos] = row[order[:npos]]
        if npos < keep:
            zeros = genes[np.nonzero(row == 0)[0][:keep]]
            top_idx[i, npos:] = np.sort(np.concatenate([zeros, outside]))[:keep - npos]
    return q0, top_idx, top_scores


def _pass2(args):
    """Per dataset and query gene: summed ZSCORE2 over the query's three gene pairs, and pair count."""
    genes, ds_indices, triples = args
    loc = _local_index(genes)
    n = len(triples)
    w_sum = np.zeros((len(ds_indices), n))
    pairs = np.zeros((len(ds_indices), n), dtype=np.int8)
    for j, k in enumerate(ds_indices):
        ds = _comp.datasets[k]
        values = centre_rows(ds.values)
        row_of = np.full(len(genes) + 1, -1)                     # last entry: genes outside the group
        row_of[loc[np.asarray(ds.gene_index)]] = np.arange(len(ds.gene_index))
        rows = row_of[triples]                                   # n x 3, -1 = not measured
        for a, b in ((0, 1), (0, 2), (1, 2)):
            both = (rows[:, a] >= 0) & (rows[:, b] >= 0)
            if not both.any():
                continue
            s = zscore2(pair_pearson(values[rows[both, a]], values[rows[both, b]]), ds.z_mean, ds.z_std)
            ok = ~np.isnan(s)
            idx = np.nonzero(both)[0][ok]
            w_sum[j, idx] += s[ok]
            pairs[j, idx] += 1
    return ds_indices, w_sum, pairs


def _search_genes(args):
    """search() for each gene, as build._search_one stores it: [(gene_id, hits, datasets)]."""
    gene_ids, top_genes, top_datasets = args
    out = []
    for gid in gene_ids:
        r = search(_comp, [gid], max_genes=top_genes, precision='float64')
        hits = [(g, s) for g, s in zip(r.gene_ids, r.gene_scores) if g != gid][:top_genes]
        tot = sum(r.raw_weights) or 1.0
        out.append((gid, hits, [(d, w / tot * 100) for d, w in zip(r.dataset_ids, r.raw_weights)][:top_datasets]))
    return out


def _chunks(items, k):
    k = max(1, min(k, len(items)))
    return [items[i::k] for i in range(k)]


def _group(pool, comp, genes, ds_indices, top_genes, top_datasets, workers, emit):
    """Precompute one gene group; emit(gene_id, hits, datasets) for each of its genes."""
    m = len(genes)
    datasets = [comp.datasets[k] for k in ds_indices]
    n_ds = len(datasets)
    small = np.array([ds.num_conds < MIN_CONDITIONS for ds in datasets])
    loc = np.full(len(comp.gene_ids), -1)
    loc[genes] = np.arange(m)

    # Single-gene dataset weights (variance) per dataset and gene, as Spell++ computes them.
    var = np.full((n_ds, m), np.nan)
    for j, ds in enumerate(datasets):
        var[j, loc[np.asarray(ds.gene_index)]] = gene_variances(ds.values)
    present = ~np.isnan(var)
    kept1 = present & ~small[:, None]                                  # datasets searched per gene
    num_weighted = present.sum(axis=0) - ((var > 0) & small[:, None]).sum(axis=0)
    del var, present
    n_kept = kept1.sum(axis=0)
    threshold = np.minimum(num_weighted, np.maximum(0.1 * n_kept, 4.0))
    special = num_weighted < 3                                          # Spell++'s equal-weights rule

    keep = min(max(top_genes + 1, 3), len(comp.gene_ids))          # search ranks every gene of the compendium
    in_group = np.zeros(len(comp.gene_ids), dtype=bool)
    in_group[genes] = True
    outside = np.nonzero(~in_group)[0][:keep]
    top_idx = np.empty((m, keep), dtype=np.int64)
    top_scores = np.empty((m, keep))
    jobs = [(genes, ds_indices, q0, min(q0 + QUERY_BLOCK, m), threshold[q0:q0 + QUERY_BLOCK], outside, keep)
            for q0 in range(0, m, QUERY_BLOCK)]
    for q0, idx, sc in pool.map(_pass1, jobs):
        top_idx[q0:q0 + len(idx)] = idx
        top_scores[q0:q0 + len(idx)] = sc

    triples = np.column_stack([np.arange(m), top_idx[:, 1], top_idx[:, 2]])
    triples[:, 1:] = np.where(in_group[triples[:, 1:]], loc[triples[:, 1:]], m)   # m: outside the group
    w_sum = np.zeros((n_ds, m))
    pairs = np.zeros((n_ds, m), dtype=np.int8)
    for idx, ws, ps in pool.map(_pass2, [(genes, c, triples) for c in _chunks(list(ds_indices), workers)]):
        j = [ds_indices.index(k) for k in idx]
        w_sum[j] = ws
        pairs[j] = ps

    positive = (pairs > 0) & (w_sum > 0)
    with np.errstate(invalid='ignore', divide='ignore'):
        w2 = np.where(positive, w_sum / np.maximum(pairs, 1), w_sum)
    del w_sum
    num_weighted2 = (positive & ~small[:, None]).sum(axis=0)
    equal2 = (num_weighted2 != 0) & (num_weighted2 < 3)

    ds_ids = np.array([ds.id for ds in datasets])
    for q in np.nonzero(~special)[0]:
        q_global = genes[q]
        hits = [(comp.gene_ids[g], math.sqrt(s)) for g, s in zip(top_idx[q], top_scores[q])
                if g != q_global][:top_genes]
        ks = np.nonzero(kept1[:, q])[0]
        w = np.ones(len(ks)) if equal2[q] else w2[ks, q]
        rank = np.argsort(-w, kind='stable')
        tot = w.sum() or 1.0
        emit(comp.gene_ids[q_global], hits,
             [(int(ds_ids[ks[r]]), float(w[r] / tot * 100)) for r in rank[:top_datasets]])

    special_ids = [comp.gene_ids[g] for g in genes[special]]
    for chunk in pool.map(_search_genes, [(c, top_genes, top_datasets) for c in _chunks(special_ids, workers * 8)]
                          if special_ids else []):
        for gid, hits, dsets in chunk:
            emit(gid, hits, dsets)
    return m, len(special_ids)


def precompute_all(comp, npz_path, top_genes=100, top_datasets=100, workers=None, log=print, emit=None):
    """Every measured gene's result as build._search_one would give it: hits = [(gene_id, sqrt score)]
    (query excluded), datasets = [(dataset_id, percent weight)].

    With emit, calls emit(gene_id, hits, datasets) for each gene as it is computed and returns None
    (results for a large MOD don't fit in memory); otherwise returns {gene_id: (hits, datasets)}.
    Genes no dataset measures get no result.
    """
    workers = workers or 1
    results = {} if emit is None else None
    if emit is None:
        def emit(gid, hits, dsets):
            results[gid] = (hits, dsets)
    groups = gene_groups(comp)
    with _pool(comp, npz_path, workers) as pool:
        for i, (genes, ds_indices) in enumerate(groups):
            n, n_special = _group(pool, comp, genes, ds_indices, top_genes, top_datasets, workers, emit)
            if len(groups) > 1 and n >= 1000:
                log('  group %d: %d genes, %d datasets (%d via the per-gene search)'
                    % (i + 1, n, len(ds_indices), n_special))
    log('  %d genes in %d group%s' % (sum(len(g) for g, _ in groups), len(groups), '' if len(groups) == 1 else 's'))
    return results
