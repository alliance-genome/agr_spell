"""The all-genes precompute must equal one search per gene."""
import numpy as np
import pytest

from spell_next import precompute
from spell_next.compendium import Compendium, Dataset
from spell_next.precompute import gene_groups, precompute_all
from spell_next.search import search


def _compendium(seed=3, edge_cases=True):
    rng = np.random.default_rng(seed)
    n_genes = 30
    datasets = []
    for d in range(8):
        n_conds = 4 if d == 7 else 9                       # one dataset too short to search
        base = rng.normal(size=n_conds)
        values = rng.normal(size=(n_genes, n_conds))
        values[:6] = base + 0.2 * rng.normal(size=(6, n_conds))      # a co-expressed module
        if edge_cases:
            values[6] = 5.0 + 1e-9 * rng.normal(size=n_conds)        # near-constant gene
            values[7] = np.where(np.arange(n_conds) == 2, 0.4, 0.0)  # identical "spike" genes
            values[8] = np.where(np.arange(n_conds) == 2, 0.2, 0.0)
        values[rng.random(values.shape) < 0.08] = np.nan             # missing values
        keep = np.sort(rng.choice(n_genes, n_genes - d, replace=False))   # genes vary by dataset
        datasets.append(Dataset(100 + d, 'd%d.pcl' % d, ['c%d' % i for i in range(n_conds)],
                                keep.astype(np.int32), values[keep], z_mean=0.05, z_std=0.5))
    return Compendium(list(range(1000, 1000 + n_genes)), ['G%d' % i for i in range(n_genes)], datasets)


def _two_species(seed=5):
    """Two groups of datasets sharing no genes (like two species), a gene no dataset measures, and genes of the
    small group measured in fewer than 3 datasets.

    Without _compendium's near-constant and spike genes: their correlations over the few conditions they share
    with another gene are floating-point noise, which differs in the last bits with the number of rows correlated
    at once (here, the query block size).
    """
    a = _compendium(seed, edge_cases=False)
    b = _compendium(seed + 1, edge_cases=False)
    shift = len(a.gene_ids) + 1                              # gene index 30 is measured nowhere
    datasets = a.datasets + [Dataset(200 + k, 'b%d.pcl' % k, d.conditions, d.gene_index + shift, d.values,
                                     d.z_mean, d.z_std) for k, d in enumerate(b.datasets[:4])]
    n = shift + len(b.gene_ids)
    return Compendium(list(range(1000, 1000 + n)), ['G%d' % i for i in range(n)], datasets)


def _check(tmp_path, comp):
    npz = str(tmp_path / 'c.npz')
    comp.save(npz)
    comp = Compendium.load(npz)
    results = precompute_all(comp, npz, top_genes=10, top_datasets=10, workers=2, log=lambda *_: None)
    measured = {comp.gene_ids[i] for ds in comp.datasets for i in ds.gene_index}
    assert set(results) == measured
    for gid in measured:
        r = search(comp, [gid], max_genes=10, precision='float64')
        hits = [(g, s) for g, s in zip(r.gene_ids, r.gene_scores) if g != gid][:10]
        tot = sum(r.raw_weights) or 1.0
        dsets = [(d, w / tot * 100) for d, w in zip(r.dataset_ids, r.raw_weights)][:10]
        got_hits, got_dsets = results[gid]
        assert [g for g, _ in got_hits] == [g for g, _ in hits], gid
        assert [s for _, s in got_hits] == pytest.approx([s for _, s in hits], abs=1e-9)
        assert [d for d, _ in got_dsets] == [d for d, _ in dsets], gid
        assert [w for _, w in got_dsets] == pytest.approx([w for _, w in dsets], abs=1e-9)


def test_precompute_matches_per_gene_search(tmp_path):
    _check(tmp_path, _compendium())


def test_gene_groups_are_computed_separately(tmp_path, monkeypatch):
    comp = _two_species()
    groups = gene_groups(comp)
    assert [(len(g), len(k)) for g, k in groups] == [(30, 8), (30, 4)]
    assert 30 not in np.concatenate([g for g, _ in groups])
    monkeypatch.setattr(precompute, 'QUERY_BLOCK', 7)        # several query blocks per group
    _check(tmp_path, comp)


def test_dataset_without_z_statistics(tmp_path):
    comp = _two_species(seed=6)
    comp.datasets[2].z_std = float('nan')                    # scores nothing, as in search
    comp.datasets[3].z_mean, comp.datasets[3].z_std = 0.3, 0.05
    _check(tmp_path, comp)


def test_block_pearson_matches_pairwise_pearson():
    from spell_next.qc import pairwise_pearson

    rng = np.random.default_rng(11)
    values = rng.normal(size=(40, 12))
    values[3] = 2.0                                          # constant row
    values[5, :10] = np.nan                                  # too few conditions left
    values[rng.random(values.shape) < 0.05] = np.nan         # some rows incomplete
    rows = np.array([0, 3, 7, 9, 20, 39])
    want = pairwise_pearson(values, rows)
    got = precompute.block_pearson(values, rows)
    assert np.array_equal(np.isnan(got), np.isnan(want))
    assert np.allclose(got[~np.isnan(got)], want[~np.isnan(want)], atol=1e-12)
