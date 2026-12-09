'use strict';

const app = document.getElementById('app');
const tooltip = document.getElementById('tooltip');
const HEATMAP_DATASETS = 8;
const HEATMAP_GENES = 15;
const GO_GENES = 50;      // GO enrichment uses the top hits only
const CLIP = 2;   // heatmap colour saturates at +/- 2 standard deviations from the gene's mean
const CELL_H = 11;
const GAP = 4;    // space between the query genes and their hits

// Heatmap display options (like SPELL's "Additional Display Options"); remembered per browser.
const SCALES = {
  z: 'Standardized (z-score)',
  fold: 'Log change from gene mean',
  rank: 'Rank order',
};
const SCHEMES = {
  bluered: { name: 'Blue / red', low: [33, 102, 172], mid: [247, 247, 247], high: [178, 24, 43] },
  redgreen: { name: 'Red / green', low: [0, 170, 0], mid: [0, 0, 0], high: [220, 0, 0] },
  yellowblue: { name: 'Yellow / blue', low: [0, 60, 220], mid: [0, 0, 0], high: [235, 220, 0] },
};
const display = (() => {
  const saved = {};
  try { Object.assign(saved, JSON.parse(localStorage.getItem('spellDisplay') || '{}')); } catch (e) { /* ignore */ }
  return { scale: SCALES[saved.scale] ? saved.scale : 'z', scheme: SCHEMES[saved.scheme] ? saved.scheme : 'bluered',
    tagSort: saved.tagSort === 'name' ? 'name' : 'count' };
})();
function saveDisplay() {
  try { localStorage.setItem('spellDisplay', JSON.stringify(display)); } catch (e) { /* ignore */ }
}

const esc = (s) => String(s ?? '').replace(/[&<>"']/g,
  (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const label = (g) => g.standard || g.systematic;
// Dataset titles and summaries may carry simple markup, e.g. "<i>rnt1</i> null mutant": shown as italics, stripped
// where HTML cannot appear (tooltips, sorting, find boxes, CSV).
const TITLE_TAGS = /<(\/?)(i|em|b|strong|sub|sup)>/gi;
const plainTitle = (s) => String(s ?? '').replace(TITLE_TAGS, '');
const titleHtml = (s) => esc(s).replace(/&lt;(\/?)(i|em|b|strong|sub|sup)&gt;/gi, '<$1$2>');
// MOD config (branding, gene link template, examples, species), loaded before the first route.
let CONFIG = { mod: { id: '', examples: [] }, links: { gene: '' }, species: [] };
const MOD = () => CONFIG.mod.id;
const multiSpecies = () => CONFIG.species.length > 1;
const geneLink = (g) => CONFIG.links.gene.replace(/\{(mod_id|systematic|standard)\}/g, (m, key) =>
  encodeURIComponent((key === 'mod_id' ? g.mod_id || g.systematic : g[key]) || g.systematic));

async function api(path, options) {
  const res = await fetch(path, options);
  const body = await res.json().catch(() => ({}));
  if (!res.ok) {
    // FastAPI sends a string, {message}, or for invalid requests a list of {msg}; HTTP/2 has no status text.
    const detail = body.detail;
    const text = typeof detail === 'string' ? detail
      : Array.isArray(detail) ? detail.map((d) => d.msg).filter(Boolean).join('; ') : detail && detail.message;
    throw new Error(text || res.statusText || `The server answered ${res.status}`);
  }
  return body;
}

// AG Grid: shared look and 10-row pages for every results table.
agGrid.ModuleRegistry.registerModules([agGrid.AllCommunityModule]);
const GRID_THEME = agGrid.themeQuartz.withPart(agGrid.colorSchemeVariable).withParams({ fontSize: 14, headerFontSize: 12 });
const darkQuery = window.matchMedia('(prefers-color-scheme: dark)');
const setGridMode = () => { document.body.dataset.agThemeMode = darkQuery.matches ? 'dark' : 'light'; };
setGridMode();
darkQuery.addEventListener('change', setGridMode);

function makeGrid(container, columnDefs, rowData) {
  return agGrid.createGrid(container, {
    theme: GRID_THEME,
    columnDefs,
    rowData,
    defaultColDef: { sortable: true, resizable: true, suppressMovable: true },
    pagination: true,
    paginationPageSize: 10,
    paginationPageSizeSelector: [10, 25, 50],
    domLayout: 'autoHeight',
    rowHeight: 60,
    suppressCellFocus: true,
    enableCellTextSelection: true,
  });
}

// "Download CSV" button for a grid; exports every row with raw (unformatted) values.
function csvButton(section, gridApi, fileName, columnKeys) {
  const btn = document.createElement('button');
  btn.type = 'button';
  btn.className = 'csv';
  btn.textContent = 'Download CSV';
  btn.addEventListener('click', () => gridApi.exportDataAsCsv({
    fileName,
    columnKeys,
    allColumns: true,
    processCellCallback: (p) => (Array.isArray(p.value)
      ? p.value.map((v) => (typeof v === 'object' ? `${v.term_id} ${v.name}` : v)).join('; ')
      : p.column.getColId() === 'title' ? plainTitle(p.value) : p.value),
  }));
  section.querySelector('h2').appendChild(btn);
}

const fileSlug = (genes) => genes.map(label).join('_').replace(/[^A-Za-z0-9_-]+/g, '').slice(0, 60) || 'query';

function cell(html) {
  const div = document.createElement('div');
  div.className = 'cell';
  div.innerHTML = `<div class="cell-inner">${html}</div>`;
  return div;
}

// "First author year · GEO · N conditions" without stray separators when parts are missing.
const datasetMeta = (d, extra = []) => [[d.first_author, d.year].filter(Boolean).join(' '), d.geo_id,
  d.pubmed_id && `PMID ${d.pubmed_id}`, ...extra].filter(Boolean).map(esc).join(' · ');

// Text a dataset filter box searches: title, authors, journal, year, GEO and PubMed IDs, tags, assay.
const datasetText = (d) => [plainTitle(d.title), d.first_author, d.authors, d.journal, d.year, d.geo_id,
  d.pubmed_id && `PMID ${d.pubmed_id} PMID:${d.pubmed_id} ${d.pubmed_id}`, d.id,
  Array.isArray(d.tags) ? d.tags.join(' ') : (d.tags || '').replaceAll('|', ' '), d.assay]
  .filter(Boolean).join(' ').toLowerCase();
// A list of GEO series or PubMed IDs ("GSE302334 GSE301493", "39565215, 38124683") matches datasets with any of
// them; otherwise every word of the filter must appear (in any field).
const DATASET_ID_WORD = /^(gse\d+|(pmid:?)?\d{5,})$/;
const datasetMatches = (d, text) => {
  const words = text.toLowerCase().split(/[\s,;]+/).filter(Boolean);
  if (words.length > 1 && words.every((w) => DATASET_ID_WORD.test(w))) {
    const ids = new Set(words.map((w) => w.replace(/^pmid:?/, '')));
    return ids.has((d.geo_id || '').toLowerCase()) || ids.has(String(d.pubmed_id || ''));
  }
  return words.every((w) => datasetText(d).includes(w));
};

function bar(text, fraction) {
  return cell(`<div class="bar"><span>${esc(text)}</span>
    <i style="width:${(100 * Math.max(0, Math.min(1, fraction))).toFixed(1)}%"></i></div>`);
}

// Back to a search results page shows it as it was left (scroll position, GO tab, heatmap page) instead of
// searching again, which takes several seconds for a long gene list. The last RESULT_PAGES pages are kept.
const RESULT_PAGES = 3;
const resultPages = new Map();      // page address -> { nodes, scroll }
let shownResults = null;            // address of the results page on screen, and how far down it is scrolled
let shownScroll = 0;
window.addEventListener('scroll', () => {
  if (shownResults === location.hash) shownScroll = window.scrollY;
}, { passive: true });

function keepResultsPage() {
  if (!shownResults || shownResults === location.hash) return;
  resultPages.delete(shownResults);
  resultPages.set(shownResults, { nodes: [...app.childNodes], scroll: shownScroll });
  while (resultPages.size > RESULT_PAGES) resultPages.delete(resultPages.keys().next().value);
  shownResults = null;
}

function restoreResultsPage() {
  const kept = resultPages.get(location.hash);
  if (!kept) return false;
  resultPages.delete(location.hash);
  app.replaceChildren(...kept.nodes);
  shownResults = location.hash;
  shownScroll = kept.scroll;
  window.scrollTo(0, kept.scroll);
  return true;
}

// Recent search results (or searches still running), by request, so returning to one doesn't search again.
const RECENT_SEARCHES = 10;
const recentSearches = new Map();
function recentSearch(key, run) {
  if (!recentSearches.has(key)) {
    const pending = run();
    pending.catch(() => recentSearches.delete(key));
    recentSearches.set(key, pending);
    while (recentSearches.size > RECENT_SEARCHES) recentSearches.delete(recentSearches.keys().next().value);
  }
  return recentSearches.get(key);
}

function route() {
  keepResultsPage();
  const [path, qs] = location.hash.slice(1).split('?');
  const [, view, arg] = path.split('/').map((p) => decodeURIComponent(p || ''));
  const params = new URLSearchParams(qs || '');
  const filter = { tags: (params.get('tags') || '').split('|').filter(Boolean), assay: params.get('assay') || '',
    find: params.get('find') || '' };
  if (view === 'search' && arg) return restoreResultsPage() || showSearch(arg, filter);
  if (view === 'dataset' && arg) return showDataset(Number(arg));
  if (view === 'datasets') return showDatasets(filter);
  if (view === 'expression' && arg) return showListing(arg, filter);
  if (view === 'help') return showHelp();
  if (view === 'about') return showAbout();
  return showHome();
}

// A dataset filter is { tags: [...], assay: '', find: '' }: datasets carrying any of the tags, of that assay,
// whose title, authors, GEO or PubMed ID contain every word of find.
const NO_FILTER = { tags: [], assay: '', find: '' };
const isFiltered = (f) => f.tags.length > 0 || Boolean(f.assay) || Boolean(f.find);
function filterQs(f = NO_FILTER, sep = '?') {
  const parts = [];
  if (f.tags && f.tags.length) parts.push(`tags=${encodeURIComponent(f.tags.join('|'))}`);
  if (f.assay) parts.push(`assay=${encodeURIComponent(f.assay)}`);
  if (f.find) parts.push(`find=${encodeURIComponent(f.find)}`);
  return parts.length ? sep + parts.join('&') : '';
}
const searchHash = (query, f) => `#/search/${encodeURIComponent(query)}${filterQs(f)}`;
const listingHash = (query, f) => `#/expression/${encodeURIComponent(query)}${filterQs(f)}`;
// "RNA-seq datasets tagged <b>stress</b> or <b>heat shock</b>"
const filterText = (f) => `${f.assay ? `<b>${esc(f.assay)}</b> ` : ''}datasets${f.tags.length ?
  ` tagged ${f.tags.map((t) => `<b>${esc(t)}</b>`).join(' or ')}` : ''}${f.find ?
  ` matching “<b>${esc(f.find)}</b>”` : ''}`;
const resultFilter = (r) => ({ tags: r.tags || [], assay: r.assay || '', find: r.find || '' });

let datasetCache = null;
async function allDatasets() {
  if (!datasetCache) datasetCache = await api('api/datasets');
  return datasetCache;
}

let assayCache = null;
async function allAssays() {
  if (!assayCache) assayCache = await api('api/assays');
  return assayCache;
}

// <select> of assays with dataset counts ('' = all); empty when fewer than two assays are recorded.
function assaySelect(id, assays, current) {
  if (assays.length < 2 && !current) return '';
  return `<select id="${id}" aria-label="Assay"><option value="">All assays</option>${assays.map((a) =>
    `<option value="${esc(a.assay)}" ${a.assay === current ? 'selected' : ''}>${esc(a.assay)} (${a.count})</option>`)
    .join('')}</select>`;
}

let tagCache = null;
async function allTags() {
  if (!tagCache) tagCache = await api('api/tags');
  return tagCache;
}

// Checkbox list of dataset tags; calls onChange(selected Set) when a box is toggled. Tags are sorted by the
// number of datasets carrying them (only the TAGS_SHOWN most used and any selected ones, until "Show all") or
// alphabetically (all of them); the choice is remembered with the display options. When the MOD's keyword list
// gives categories, tags are grouped under them (in keyword-list order; tags not in the list go under "Other"),
// and each tag's definition shows on hover.
const TAGS_SHOWN = 15;
const TAG_SORTS = { count: 'Most used', name: 'A–Z' };

function tagPicker(container, byCount, selected, onChange) {
  container.classList.add('tag-picker');
  const alpha = display.tagSort === 'name';
  const top = new Set(byCount.slice(0, TAGS_SHOWN).map((t) => t.tag));
  const tags = alpha ?
    [...byCount].sort((a, b) => a.tag.localeCompare(b.tag, undefined, { sensitivity: 'base' })) : byCount;
  const hidden = (t) => !alpha && !top.has(t.tag) && !selected.has(t.tag);
  const extra = tags.filter(hidden).length;
  const chip = (t) => `<label class="tag${hidden(t) ? ' more' : ''}"${t.definition ?
    ` title="${esc(t.definition)}"` : ''}>
    <input type="checkbox" data-tag="${esc(t.tag)}" ${selected.has(t.tag) ? 'checked' : ''}>
    ${esc(t.tag)} <span class="sub">${t.count}</span></label>`;
  let body = tags.map(chip).join('');
  if (tags.some((t) => t.category)) {
    const groups = new Map();
    for (const t of [...byCount].sort((a, b) => (a.position ?? Infinity) - (b.position ?? Infinity))) {
      if (!groups.has(t.category || 'Other')) groups.set(t.category || 'Other', []);
    }
    for (const t of tags) groups.get(t.category || 'Other').push(t);
    body = [...groups].map(([name, ts]) => `<div class="tag-group${ts.every(hidden) ? ' more' : ''}">
      <span class="tag-group-name">${esc(name)}</span><div class="tag-group-tags">${ts.map(chip).join('')}</div>
      </div>`).join('');
  }
  container.innerHTML = `<span class="tag-sort" role="group" aria-label="Sort tags">Sort:
    ${Object.entries(TAG_SORTS).map(([k, v]) => `<button type="button" class="secondary" data-sort="${k}"
      aria-pressed="${(display.tagSort || 'count') === k}">${v}</button>`).join('')}</span>` + body +
    (extra ? `<button type="button" class="tag-toggle secondary" aria-expanded="false">Show all ${tags.length}
      tags</button>` : '');
  container.querySelectorAll('.tag-sort button').forEach((b) => b.addEventListener('click', () => {
    if (display.tagSort === b.dataset.sort) return;
    display.tagSort = b.dataset.sort;
    saveDisplay();
    container.classList.remove('show-all');
    tagPicker(container, byCount, selected, onChange);
  }));
  const toggle = container.querySelector('.tag-toggle');
  if (toggle) {
    toggle.addEventListener('click', () => {
      const open = container.classList.toggle('show-all');
      toggle.setAttribute('aria-expanded', open);
      toggle.textContent = open ? 'Show fewer tags' : `Show all ${tags.length} tags`;
    });
  }
  container.querySelectorAll('input').forEach((box) => box.addEventListener('change', () => {
    if (box.checked) selected.add(box.dataset.tag); else selected.delete(box.dataset.tag);
    onChange(selected);
  }));
}

const TAGS_NAMED = 4;     // the filter header names up to this many selected tags, then "and N more"

// "Restrict to an assay or to datasets with these tags" panel; hashFor(filter) gives the page to open.
function tagFilterHtml(what, f) {
  const named = f.tags.slice(0, TAGS_NAMED).join(', ') +
    (f.tags.length > TAGS_NAMED ? ` and ${f.tags.length - TAGS_NAMED} more` : '');
  const chosen = [f.assay, f.tags.length ? `${f.tags.length > 1 ? 'tags' : 'tag'}: ${named}` : '',
    f.find ? `matching “${f.find}”` : ''].filter(Boolean).join('; ');
  return `<details class="tagfilter">
      <summary title="${esc([f.assay, f.tags.join(', '), f.find].filter(Boolean).join('; '))}">Restrict the ${what}
        to an assay, to datasets with these tags${what === 'search' ? ', or to datasets you list' : ''}${
        chosen ? ` <span class="chosen">(${esc(chosen)})</span>` : ''}
      </summary>
      <div id="assay-panel" class="assay-pick"></div>${what === 'search' ? `
      <label class="restrict-find">Only datasets matching
        <input type="search" id="restrict-find" value="${esc(f.find)}"
          placeholder="title words, or a list of GEO / PubMed IDs, e.g. GSE302334 GSE301493"></label>` : ''}
      <div id="tag-panel" class="tag-picker"><p class="loading">Loading tags…</p></div>
      <div class="tag-actions"><button type="button" id="tags-apply">Apply</button>
        <button type="button" id="tags-clear" class="secondary">Clear</button></div>
    </details>`;
}

function tagFilter(f, hashFor) {
  const picked = new Set(f.tags);
  allTags().then((all) => tagPicker(document.getElementById('tag-panel'), all, picked, () => {}))
    .catch((err) => { document.getElementById('tag-panel').innerHTML = `<p class="notice">${esc(err.message)}</p>`; });
  allAssays().then((assays) => {
    const html = assaySelect('assay-select', assays, f.assay);
    if (html) document.getElementById('assay-panel').innerHTML = `<label>Assay ${html}</label>`;
  }).catch(() => {});
  const assay = () => (document.getElementById('assay-select') || { value: f.assay }).value;
  document.getElementById('tags-apply').addEventListener('click', () => {
    location.hash = hashFor({ tags: [...picked], assay: assay(),
      find: (document.getElementById('restrict-find') || { value: f.find }).value.trim() });
  });
  document.getElementById('tags-clear').addEventListener('click', () => { location.hash = hashFor(NO_FILTER); });
}

function showHome() {
  document.getElementById('search-input').value = '';
  const m = CONFIG.mod;
  const listing = m.listing_example || '';
  app.innerHTML = `
    <h1>Find genes co-expressed with your query</h1>
    <p>SPELL (Serial Pattern of Expression Levels Locator) is a query-driven search engine for large gene
      expression microarray and RNA-seq compendia. Given a small set of query genes, SPELL identifies which
      datasets are most informative for these genes, then within those datasets additional genes are identified
      with expression profiles most similar to the query set.<span id="home-counts"></span></p>
    <p>To use SPELL, simply enter a set of ${esc(m.species || m.organism || '')} gene names (defined by
      ${esc(m.id)}) into the search box above and click "Search". Systematic names, standard names, aliases and
      ${esc(m.id)} gene IDs all work.</p>
    <p>Examples: ${m.examples.map((e) => `<a href="#/search/${encodeURIComponent(e)}">${esc(e)}</a>`).join(' · ')}</p>
    <p class="sub">To see the expression of genes without a co-expression search, use a listing${listing ?
      `, e.g. <a href="#/expression/${encodeURIComponent(listing)}">${esc(listing)}</a>` : ''}.
      Browse or filter all datasets by topic on the <a href="#/datasets">Datasets</a> page.</p>
    <p class="sub">Rebuilt from the original SPELL. Scores use corrected correlation arithmetic, so they can
      differ slightly from the original SPELL site.</p>`;
  api('api/info').then((i) => {
    const box = document.getElementById('home-counts');
    if (!box || !i.datasets) return;
    const n = (x) => Number(x || 0).toLocaleString();
    box.textContent = ` This instance of SPELL currently contains ${n(i.datasets)} datasets representing
      ${n(i.conditions)} total samples from ${n(i.publications)} published studies (${n(i.geo_series)} GEO
      series).`.replace(/\s+/g, ' ');
  }).catch(() => {});
}

async function showSearch(query, filter = NO_FILTER) {
  document.getElementById('search-input').value = query;
  app.innerHTML = `<p class="loading">Searching for ${esc(query)}…</p>`;
  const page = location.hash;
  let result;
  try {
    result = await recentSearch(JSON.stringify([query, filter]), () => runSearch(query, filter));
  } catch (err) {
    if (location.hash !== page) return;
    app.innerHTML = `<p class="notice">${esc(err.message)}${isFiltered(filter) ?
      `. <a href="${searchHash(query)}">Search all datasets</a>` : ''}</p>`;
    return;
  }
  if (location.hash !== page) return;           // the user went elsewhere while it searched
  renderResults(result, query);
  shownResults = page;
  shownScroll = 0;
}

// The search behind a results page: a precomputed single-gene result where there is one, otherwise a live search.
async function runSearch(query, filter) {
  const names = query.split(/[\s,;]+/).filter(Boolean);
  const max = CONFIG.max_query_genes || 200;
  if (names.length > max) {
    throw new Error(`SPELL searches up to ${max} genes at a time; this list has ${names.length}. ` +
      'Please search with a shorter list');
  }
  const lookup = await api(`api/genes/lookup?q=${encodeURIComponent(names.join(' '))}`);
  if (isFiltered(filter)) {
    let ids = null;
    if (filter.find) {
      ids = (await allDatasets()).filter((d) => datasetMatches(d, filter.find)).map((d) => d.id);
      if (!ids.length) throw new Error(`No dataset matches “${filter.find}”`);
    }
    const result = await api('api/search', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ genes: names, limit: 100, datasets: 100, tags: filter.tags,
        assay: filter.assay || null, dataset_ids: ids }),
    });
    result.find = filter.find;
    return result;
  }
  if (lookup.genes.length === 1) {
    const result = await api(`api/genes/${lookup.genes[0].id}/coexpression?limit=100&datasets=100`);
    result.unknown = lookup.unknown;
    result.ambiguous = lookup.ambiguous;
    return result;
  }
  return api('api/search', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ genes: names, limit: 100, datasets: 100 }),
  });
}

function renderResults(r, query) {
  const notices = [];
  if (r.unknown && r.unknown.length) notices.push(`Not found: ${r.unknown.map(esc).join(', ')}`);
  for (const a of r.ambiguous || []) {
    notices.push(`${esc(a.name)} matches several genes: ` +
      a.candidates.map((c) => `<a href="#/search/${encodeURIComponent(c.systematic)}">${esc(label(c))}
        (${esc(c.systematic)})</a>`).join(', '));
  }
  const maxScore = Math.max(...r.genes.map((g) => g.score), 1e-9);
  const maxWeight = Math.max(...r.datasets.map((d) => d.weight), 1e-9);
  const single = r.query.length === 1;

  app.innerHTML = `
    <h1>${single ? 'Genes co-expressed with' : 'Genes co-expressed with this set'}</h1>
    <div class="chips">${r.query.map((g) => `<span class="chip" title="${esc(g.description)}">
      ${esc(label(g))}</span>`).join('')}</div>
    ${notices.map((n) => `<p class="notice">${n}</p>`).join('')}
    <p class="sub">${r.source === 'live' ? 'Live search' : 'Precomputed result'} ·
      top ${r.genes.length} genes · ${r.datasets.length} most informative datasets shown</p>
    ${isFiltered(resultFilter(r)) ? `<p class="notice">Searched only the ${r.datasets_searched}
      ${filterText(resultFilter(r))}. <a href="${searchHash(query)}">Search all datasets</a></p>` : ''}
    <p class="sub"><a href="${listingHash(query, resultFilter(r))}">Show the expression of the query genes only</a>
      (no co-expression search)</p>
    ${tagFilterHtml('search', resultFilter(r))}
    <div class="ds-tools"><input type="search" id="results-filter" aria-label="Find a dataset in these results"
      placeholder="Find a dataset in these results: title, author, or GEO / PubMed ID(s)…"></div>
    <p class="sub" id="results-count" hidden></p>
    <h2>Expression in the most informative datasets</h2>
    <div id="heatmaps"></div>
    <div class="grid">
      <section>
        <h2>Co-expressed genes</h2>
        <div id="genes-grid"></div>
      </section>
      <section>
        <h2>Most informative datasets</h2>
        <div id="datasets-grid"></div>
      </section>
    </div>
    <h2>GO enrichment of the top ${Math.min(GO_GENES, r.genes.length)} genes</h2>
    <div class="tabs" role="tablist">
      ${[['P', 'Process'], ['F', 'Function'], ['C', 'Component']].map(([a, l], i) =>
        `<button type="button" role="tab" data-aspect="${a}" aria-selected="${i === 0}">${l}</button>`).join('')}
    </div>
    <div id="go-results"><p class="loading">Calculating enrichment…</p></div>`;

  const slug = fileSlug(r.query);
  const genesGrid = makeGrid(document.getElementById('genes-grid'), [
    { headerName: '#', field: 'rank', width: 64, type: 'numericColumn' },
    { headerName: 'Systematic name', field: 'systematic', hide: true },
    { headerName: `${MOD()} ID`, field: 'mod_id', hide: true },
    { headerName: 'Species', field: 'species', width: 170, hide: !multiSpecies() },
    { headerName: 'Gene', field: 'label', width: 150, cellRenderer: (c) => cell(
      `<a href="#/search/${encodeURIComponent(c.data.systematic)}">${esc(c.value)}</a><br>
       <a class="sub nowrap" href="${geneLink(c.data)}" target="_blank" rel="noopener">${esc(c.data.systematic)}&nbsp;↗</a>`) },
    { headerName: 'Score', field: 'score', width: 130, sort: 'desc',
      cellRenderer: (c) => bar(c.value.toFixed(2), c.value / maxScore) },
    { headerName: 'Description', field: 'description', flex: 1, minWidth: 220,
      cellRenderer: (c) => cell(`<div class="clamp" title="${esc(c.value)}">${esc(c.value)}</div>`) },
  ], r.genes.map((g, i) => ({ ...g, rank: i + 1, label: label(g) })));
  csvButton(document.getElementById('genes-grid').parentElement, genesGrid, `spell-next_${slug}_genes.csv`,
    ['rank', 'label', 'systematic', 'mod_id', 'species', 'score', 'description']);

  const datasetsGrid = makeGrid(document.getElementById('datasets-grid'), [
    { headerName: '#', field: 'rank', width: 64, type: 'numericColumn' },
    { headerName: 'Dataset ID', field: 'id', hide: true },
    { headerName: 'First author', field: 'first_author', hide: true },
    { headerName: 'Year', field: 'year', hide: true },
    { headerName: 'GEO', field: 'geo_id', hide: true },
    { headerName: 'PubMed', field: 'pubmed_id', hide: true },
    { headerName: 'Conditions', field: 'num_conds', hide: true },
    { headerName: 'Assay', field: 'assay', hide: true },
    { headerName: 'Species', field: 'species', width: 170, hide: !multiSpecies() },
    { headerName: 'Dataset', field: 'title', flex: 1, minWidth: 240, cellRenderer: (c) => cell(
      `<div class="clamp1"><a href="#/dataset/${c.data.id}" title="${esc(plainTitle(c.value))}">${
          titleHtml(c.value)}</a></div>
       <span class="sub">${datasetMeta(c.data, [`${c.data.num_conds} conditions`])}</span>`) },
    { headerName: 'Weight', field: 'weight', width: 120, sort: 'desc',
      cellRenderer: (c) => bar(`${c.value.toFixed(1)}%`, c.value / maxWeight) },
  ], r.datasets.map((d, i) => ({ ...d, rank: i + 1 })));
  csvButton(document.getElementById('datasets-grid').parentElement, datasetsGrid, `spell-next_${slug}_datasets.csv`,
    ['rank', 'id', 'title', 'first_author', 'year', 'geo_id', 'pubmed_id', 'num_conds', 'assay', 'species', 'weight']);

  const hitIds = r.genes.slice(0, GO_GENES).map((g) => g.id);
  const goBox = document.getElementById('go-results');
  const tabs = app.querySelectorAll('.tabs button');
  tabs.forEach((b) => b.addEventListener('click', () => {
    tabs.forEach((x) => x.setAttribute('aria-selected', x === b));
    showEnrichment(goBox, hitIds, b.dataset.aspect, r.query);
  }));
  showEnrichment(goBox, hitIds, 'P', r.query);

  tagFilter(resultFilter(r), (f) => searchHash(query, f));

  const genes = [...r.query, ...r.genes.slice(0, HEATMAP_GENES)];
  const heatmaps = document.getElementById('heatmaps');
  heatmapPager(heatmaps, r.datasets, genes, r.query.length);
  findBox('results', r.datasets, (shown) => {
    datasetsGrid.setGridOption('rowData', shown.map((d) => ({ ...d, rank: r.datasets.indexOf(d) + 1 })));
    if (shown.length) heatmapPager(heatmaps, shown, genes, r.query.length);
    else heatmaps.innerHTML = '<p class="sub">No dataset matches.</p>';
  });
}

// "Find a dataset" box (#<prefix>-filter, count in #<prefix>-count): calls show(matching datasets) as the user
// types; onText(text) is told the text too (e.g. to keep it in the page address).
function findBox(prefix, datasets, show, onText = () => {}) {
  const input = document.getElementById(`${prefix}-filter`);
  let timer = null;
  const apply = () => {
    const text = input.value.trim();
    const shown = text ? datasets.filter((d) => datasetMatches(d, text)) : datasets;
    const count = document.getElementById(`${prefix}-count`);
    count.hidden = !text;
    count.textContent = `${shown.length} of ${datasets.length} datasets match “${text}”.`;
    show(shown);
    onText(text);
  };
  input.addEventListener('input', () => { clearTimeout(timer); timer = setTimeout(apply, 200); });
  return apply;
}

// Heatmaps for a list of datasets, HEATMAP_DATASETS per page.
function heatmapPager(box, datasets, genes, nQuery) {
  const pages = Math.max(1, Math.ceil(datasets.length / HEATMAP_DATASETS));
  let page = 0;
  box.innerHTML = `
    <div class="display-options">
      <label>Scale <select data-opt="scale">${Object.entries(SCALES).map(([k, v]) =>
        `<option value="${k}" ${display.scale === k ? 'selected' : ''}>${esc(v)}</option>`).join('')}</select></label>
      <label>Colours <select data-opt="scheme">${Object.entries(SCHEMES).map(([k, v]) =>
        `<option value="${k}" ${display.scheme === k ? 'selected' : ''}>${esc(v.name)}</option>`).join('')}</select></label>
    </div>
    <div class="legend"></div>
    <div class="pager">
      <button type="button" data-step="-1">‹ Previous</button>
      <span class="pager-label"></span>
      <button type="button" data-step="1">Next ›</button>
    </div>
    <div class="heatmaps"></div>`;
  const grid = box.querySelector('.heatmaps');
  const legend = () => {
    const what = {
      z: `higher than the gene's average in that dataset (±${CLIP} standard deviations)`,
      fold: `higher than the gene's average in that dataset (±${CLIP} log units)`,
      rank: 'higher-ranked condition for that gene in that dataset',
    }[display.scale];
    box.querySelector('.legend').innerHTML = `<span>lower</span>
      <span class="ramp" style="background:${rampCss()}"></span>
      <span>${esc(what)}. Click a heatmap to enlarge it, with condition names and downloads.</span>`;
  };
  box.querySelectorAll('.display-options select').forEach((sel) => sel.addEventListener('change', () => {
    display[sel.dataset.opt] = sel.value;
    saveDisplay();
    legend();
    show();
  }));
  legend();
  const show = () => {
    const first = page * HEATMAP_DATASETS;
    const shown = datasets.slice(first, first + HEATMAP_DATASETS);
    box.querySelector('.pager-label').textContent =
      `Datasets ${first + 1}–${first + shown.length} of ${datasets.length}`;
    box.querySelector('[data-step="-1"]').disabled = page === 0;
    box.querySelector('[data-step="1"]').disabled = page >= pages - 1;
    grid.innerHTML = '';
    shown.forEach((d) => drawHeatmap(grid, d, genes, nQuery));
  };
  box.querySelectorAll('.pager button').forEach((b) => b.addEventListener('click', () => {
    page = Math.min(pages - 1, Math.max(0, page + Number(b.dataset.step)));
    show();
  }));
  show();
}

// Works on its own box, not by element ID: the answer may arrive while the page is off screen (kept for Back).
async function showEnrichment(box, geneIds, aspect, queryGenes) {
  box.innerHTML = '<p class="loading">Calculating enrichment…</p>';
  box.dataset.aspect = aspect;
  let e;
  try {
    e = await api('api/go-enrichment', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ gene_ids: geneIds, aspect, max_results: 100 }),
    });
  } catch (err) {
    if (box.dataset.aspect === aspect) box.innerHTML = `<p class="notice">${esc(err.message)}</p>`;
    return;
  }
  if (box.dataset.aspect !== aspect) return;        // another tab was picked meanwhile
  const sig = e.terms.filter((t) => t.fdr < 0.05);
  const p = (v) => (v < 1e-3 ? v.toExponential(1) : v.toFixed(3));
  const source = `GO ${esc(e.versions.go_ontology || '')}, ${esc(MOD())} annotations
    ${esc(e.versions.go_annotations || '')}; background: ${e.background_size} annotated genes${
    multiSpecies() && e.species ? ` of ${esc(e.species)}` : ''}`;
  if (!sig.length) {
    box.innerHTML = `<p class="sub">No ${esc(e.aspect.replace('_', ' '))} terms enriched at FDR &lt; 5%. ${source}</p>`;
    return;
  }
  const quickGO = (id) => `https://www.ebi.ac.uk/QuickGO/term/${encodeURIComponent(id)}`;
  box.innerHTML = `<h2 class="csv-row"></h2><div class="go-grid"></div>
    <p class="sub">Hypergeometric test, Bonferroni-corrected p and Benjamini-Hochberg FDR. Terms with the same
      genes from the list as a higher-ranked term are listed under it ("also"). ${source}</p>`;
  const goGrid = makeGrid(box.querySelector('.go-grid'), [
    { headerName: 'GO ID', field: 'term_id', hide: true },
    { headerName: 'p', field: 'p_value', hide: true },
    { headerName: 'Also (same list genes)', field: 'also', hide: true },
    { headerName: 'GO term', field: 'name', flex: 2, minWidth: 260, cellRenderer: (c) => cell(
      `<a href="${quickGO(c.data.term_id)}" target="_blank" rel="noopener">${esc(c.value)}</a>
       <span class="sub nowrap">${esc(c.data.term_id)}</span>
       ${c.data.also.length ? `<div class="also clamp1" title="${esc(c.data.also.map((a) => a.name).join('; '))}">also:
         ${c.data.also.map((a) => `<a href="${quickGO(a.term_id)}" target="_blank" rel="noopener">${esc(a.name)}</a>`)
           .join(', ')}</div>` : ''}`) },
    { headerName: 'In list', field: 'list_count', width: 100, type: 'numericColumn',
      valueFormatter: (c) => `${c.value}/${c.data.list_size}` },
    { headerName: 'Genome', field: 'background_count', width: 110, type: 'numericColumn',
      valueFormatter: (c) => `${c.value}/${c.data.background_size}` },
    { headerName: 'Corrected p', field: 'p_bonferroni', width: 125, type: 'numericColumn',
      valueFormatter: (c) => p(c.value) },
    { headerName: 'FDR', field: 'fdr', width: 100, type: 'numericColumn', sort: 'asc',
      valueFormatter: (c) => p(c.value) },
    { headerName: 'Genes', field: 'genes', flex: 2, minWidth: 220, sortable: false,
      cellRenderer: (c) => cell(`<div class="clamp" title="${esc(c.value.join(', '))}">${c.value.map(esc).join(', ')}</div>`) },
  ], sig);
  csvButton(box, goGrid, `spell-next_${fileSlug(queryGenes)}_go_${aspect}.csv`,
    ['term_id', 'name', 'list_count', 'background_count', 'p_value', 'p_bonferroni', 'fdr', 'genes', 'also']);
}

async function drawHeatmap(box, dataset, genes, nQuery) {
  const card = document.createElement('div');
  card.className = 'heatmap';
  card.innerHTML = `<h3><a href="#/dataset/${dataset.id}">${titleHtml(dataset.title)}</a></h3>
    <div class="meta">${esc(dataset.first_author || '')} ${esc(dataset.year || '')}
      <button type="button" class="enlarge secondary" disabled>Enlarge</button></div>`;
  box.appendChild(card);
  let data;
  try {
    data = await api(`api/datasets/${dataset.id}/expression?genes=${genes.map((g) => g.id).join(',')}`);
  } catch (err) {
    card.insertAdjacentHTML('beforeend', `<p class="notice">${esc(err.message)}</p>`);
    return;
  }
  const nCond = data.conditions.length;
  const z = data.rows.map((row) => zscores(row.values));
  const mapped = data.rows.map((row) => mapValues(row.values));
  const rowTop = (gi) => gi * CELL_H + (gi >= nQuery ? GAP : 0);

  // One canvas pixel per condition, stretched horizontally; rows keep CELL_H px so labels line up.
  const canvas = document.createElement('canvas');
  canvas.width = nCond;
  canvas.height = rowTop(genes.length);
  canvas.style.height = `${canvas.height}px`;
  canvas.setAttribute('role', 'img');
  canvas.setAttribute('aria-label', `Expression heatmap for ${plainTitle(dataset.title)}`);
  const ctx = canvas.getContext('2d');
  mapped.forEach((vals, gi) => {
    for (let c = 0; c < nCond; c++) {
      ctx.fillStyle = colour(vals ? vals[c] : null);
      ctx.fillRect(c, rowTop(gi), 1, CELL_H - 1);
    }
  });
  canvas.addEventListener('mousemove', (ev) => {
    const rect = canvas.getBoundingClientRect();
    const c = Math.floor((ev.clientX - rect.left) * nCond / rect.width);
    const y = ev.clientY - rect.top;
    const gi = y < nQuery * CELL_H ? Math.floor(y / CELL_H) : Math.floor((y - GAP) / CELL_H);
    const row = data.rows[gi];
    if (!row || c < 0 || c >= nCond) { tooltip.hidden = true; return; }
    const v = row.values ? row.values[c] : null;
    tooltip.textContent = `${label(genes[gi])} · ${data.conditions[c]} · ` +
      (v === null ? 'no data' : `${v.toFixed(2)} from mean (z ${z[gi][c].toFixed(1)})`) + ' · click to enlarge';
    tooltip.style.left = `${ev.clientX + 12}px`;
    tooltip.style.top = `${ev.clientY + 12}px`;
    tooltip.hidden = false;
  });
  canvas.addEventListener('mouseleave', () => { tooltip.hidden = true; });
  const enlarge = () => { tooltip.hidden = true; openHeatmap(dataset, genes, nQuery, data); };
  canvas.addEventListener('click', enlarge);
  const button = card.querySelector('.enlarge');
  button.disabled = false;
  button.addEventListener('click', enlarge);

  const labels = document.createElement('div');
  labels.className = 'labels';
  labels.innerHTML = genes.map((g, gi) => `<div style="top:${rowTop(gi)}px"
    class="${gi < nQuery ? 'q' : ''}">${esc(label(g))}</div>`).join('');
  labels.style.height = `${canvas.height}px`;
  const body = document.createElement('div');
  body.className = 'hm-body';
  body.append(labels, canvas);
  card.appendChild(body);
}

// Enlarged heatmap of one dataset: bigger cells, gene and condition names, and downloads of the picture (PNG)
// and of the values behind it (TSV). Clicking a row opens that gene's profile.
const BIG = { cellH: 16, minCellW: 10, maxCellW: 32, pad: 10, gap: 6, maxCondLabel: 220, exportCondLabel: 320 };

// Text cut to fit maxWidth px with an ellipsis.
function fitText(ctx, text, maxWidth) {
  if (ctx.measureText(text).width <= maxWidth) return text;
  let lo = 0, hi = text.length;
  while (lo < hi) {
    const mid = Math.ceil((lo + hi) / 2);
    if (ctx.measureText(`${text.slice(0, mid)}…`).width <= maxWidth) lo = mid; else hi = mid - 1;
  }
  return `${text.slice(0, lo)}…`;
}

// Draw the enlarged heatmap on canvas at the given pixel ratio; returns the layout for hit testing.
// exporting adds the dataset title and a colour legend, and uses light colours whatever the page's theme.
function renderBigHeatmap(canvas, view, cellW, ratio, exporting) {
  const css = getComputedStyle(document.documentElement);
  const ink = exporting ? { bg: '#ffffff', text: '#1d232b', muted: '#5d6773' }
    : { bg: css.getPropertyValue('--bg').trim(), text: css.getPropertyValue('--text').trim(),
      muted: css.getPropertyValue('--muted').trim() };
  const font = (size, bold) => `${bold ? '700 ' : ''}${size}px Lato, "Helvetica Neue", Arial, sans-serif`;
  const ctx = canvas.getContext('2d');
  const { genes, nQuery, conditions, mapped } = view;
  ctx.font = font(12, true);
  const labelW = Math.ceil(Math.max(40, ...genes.map((g) => ctx.measureText(label(g)).width))) + 8;
  ctx.font = font(11);
  const condH = Math.ceil(Math.min(exporting ? BIG.exportCondLabel : BIG.maxCondLabel,
    Math.max(20, ...conditions.map((c) => ctx.measureText(c).width)))) + 6;
  const titleH = exporting ? 24 : 0;
  const legendH = exporting ? 28 : 0;
  const rowTop = (gi) => gi * BIG.cellH + (gi >= nQuery ? BIG.gap : 0);
  const x0 = BIG.pad + labelW;
  const y0 = BIG.pad + titleH + condH;
  const title = `${plainTitle(view.title)}${view.meta ? ` (${view.meta})` : ''}`;
  const legendText = `lower … higher (${SCALES[display.scale]}); grey: no data`;
  let width = x0 + conditions.length * cellW + BIG.pad;
  if (exporting) {      // room for the legend, and for the title up to 900 px, even with few conditions
    const legendW = x0 + 128 + ctx.measureText(legendText).width + BIG.pad;
    ctx.font = font(13, true);
    width = Math.ceil(Math.max(width, legendW, Math.min(900, ctx.measureText(title).width + 2 * BIG.pad)));
  }
  const height = y0 + rowTop(genes.length) + legendH + BIG.pad;
  canvas.width = Math.round(width * ratio);
  canvas.height = Math.round(height * ratio);
  canvas.style.width = `${width}px`;
  canvas.style.height = `${height}px`;
  ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
  ctx.fillStyle = ink.bg;
  ctx.fillRect(0, 0, width, height);
  ctx.textBaseline = 'middle';
  if (exporting) {
    ctx.font = font(13, true);
    ctx.fillStyle = ink.text;
    ctx.fillText(fitText(ctx, title, width - 2 * BIG.pad), BIG.pad, BIG.pad + 8);
  }
  // Condition names, read bottom to top above their columns.
  ctx.font = font(11);
  ctx.fillStyle = ink.muted;
  conditions.forEach((c, i) => {
    ctx.save();
    ctx.translate(x0 + i * cellW + cellW / 2, y0 - 4);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText(fitText(ctx, c, condH - 6), 0, 0);
    ctx.restore();
  });
  genes.forEach((g, gi) => {
    const top = y0 + rowTop(gi);
    ctx.font = font(12, gi < nQuery);
    ctx.fillStyle = gi < nQuery ? ink.text : ink.muted;
    ctx.textAlign = 'right';
    ctx.fillText(label(g), x0 - 6, top + BIG.cellH / 2);
    ctx.textAlign = 'left';
    const vals = mapped[gi];
    for (let c = 0; c < conditions.length; c++) {
      ctx.fillStyle = colour(vals ? vals[c] : null);
      ctx.fillRect(x0 + c * cellW, top, cellW - 1, BIG.cellH - 1);
    }
  });
  if (exporting) {
    const y = y0 + rowTop(genes.length) + 10;
    const grad = ctx.createLinearGradient(x0, 0, x0 + 120, 0);
    [[0, -1], [0.5, 0], [1, 1]].forEach(([at, t]) => grad.addColorStop(at, colour(t)));
    ctx.fillStyle = grad;
    ctx.fillRect(x0, y, 120, 10);
    ctx.font = font(11);
    ctx.fillStyle = ink.muted;
    ctx.fillText(legendText, x0 + 128, y + 5);
  }
  return { x0, y0, cellW, rowTop };
}

async function openHeatmap(dataset, genes, nQuery, data) {
  const dialog = document.getElementById('heatmap-view');
  const body = dialog.querySelector('.heatmap-view-body');
  const meta = [[dataset.first_author, dataset.year].filter(Boolean).join(' '), dataset.geo_id]
    .filter(Boolean).join(', ');
  dialog.querySelector('.heatmap-view-title').innerHTML =
    `<a href="#/dataset/${dataset.id}">${titleHtml(dataset.title)}</a>`;
  dialog.querySelector('.heatmap-view-meta').textContent =
    `${meta ? `${meta} · ` : ''}${data.conditions.length} conditions · ${SCALES[display.scale]}`;
  body.innerHTML = `<div class="heatmap-view-actions">
      <button type="button" class="secondary" data-get="png">Download image (PNG)</button>
      <button type="button" class="secondary" data-get="tsv">Download values (TSV)</button>
      <span class="sub">Hover a cell for its value; click a row for that gene's profile.</span>
    </div>
    <div class="heatmap-view-scroll"><canvas role="img"
      aria-label="Expression heatmap for ${esc(plainTitle(dataset.title))}"></canvas></div>
    <div class="heatmap-view-tip" hidden></div>`;
  const canvas = body.querySelector('canvas');
  const tip = body.querySelector('.heatmap-view-tip');
  const scroll = body.querySelector('.heatmap-view-scroll');
  if (!dialog.open) dialog.showModal();

  const view = { title: dataset.title, meta, genes, nQuery, conditions: data.conditions,
    mapped: data.rows.map((row) => mapValues(row.values)) };
  const fit = Math.floor((scroll.clientWidth - 160) / Math.max(1, view.conditions.length));
  const cellW = Math.max(BIG.minCellW, Math.min(BIG.maxCellW, fit));
  const layout = renderBigHeatmap(canvas, view, cellW, window.devicePixelRatio || 1, false);

  const at = (ev) => {
    const rect = canvas.getBoundingClientRect();
    const x = ev.clientX - rect.left - layout.x0;
    const y = ev.clientY - rect.top - layout.y0;
    const gi = genes.findIndex((g, i) => y >= layout.rowTop(i) && y < layout.rowTop(i) + BIG.cellH);
    const c = Math.floor(x / layout.cellW);
    return { gi, c: x >= 0 && c < view.conditions.length ? c : -1 };
  };
  canvas.addEventListener('mousemove', (ev) => {
    const { gi, c } = at(ev);
    canvas.style.cursor = gi >= 0 ? 'pointer' : 'default';
    const row = data.rows[gi];
    if (gi < 0 || c < 0 || !row) { tip.hidden = true; return; }
    const v = row.values ? row.values[c] : null;
    tip.textContent = `${label(genes[gi])} · ${view.conditions[c]} · ` +
      (v === null ? 'no data' : `${v.toFixed(2)} from the gene's mean`);
    tip.style.left = `${ev.clientX + 12}px`;
    tip.style.top = `${ev.clientY + 12}px`;
    tip.hidden = false;
  });
  canvas.addEventListener('mouseleave', () => { tip.hidden = true; });
  canvas.addEventListener('click', (ev) => {
    const { gi } = at(ev);
    if (gi >= 0) { tip.hidden = true; openProfile(dataset, genes[gi]); }
  });

  const stem = `${MOD().toLowerCase()}_spell_dataset${dataset.id}_${fileSlug(genes.slice(0, nQuery))}`;
  body.querySelector('[data-get="png"]').addEventListener('click', () => {
    const out = document.createElement('canvas');
    renderBigHeatmap(out, view, cellW, 2, true);
    out.toBlob((blob) => saveBlob(blob, `${stem}_heatmap.png`), 'image/png');
  });
  body.querySelector('[data-get="tsv"]').addEventListener('click', async (ev) => {
    const btn = ev.currentTarget;
    btn.disabled = true;
    try {
      const raw = await api(`api/datasets/${dataset.id}/expression?genes=${genes.map((g) => g.id).join(',')}&raw=true`);
      const clean = (t) => String(t ?? '').replace(/[\t\r\n]+/g, ' ');
      const lines = [['systematic', 'name', ...raw.conditions].map(clean).join('\t')];
      raw.rows.forEach((row, gi) => lines.push([genes[gi].systematic, genes[gi].standard || '',
        ...(row.raw || raw.conditions.map(() => null)).map((v) => (v === null ? '' : v))].map(clean).join('\t')));
      saveBlob(new Blob([`${lines.join('\n')}\n`], { type: 'text/tab-separated-values' }), `${stem}_values.tsv`);
    } catch (err) {
      body.querySelector('.heatmap-view-actions .sub').textContent = err.message;
    } finally {
      btn.disabled = false;
    }
  });
}

function saveBlob(blob, fileName) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = fileName;
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

// About page: the expression archives, by species where the build split them (sites with several species).
function archiveList(archives) {
  const link = (a, text) => `<a href="api/downloads/data/${encodeURIComponent(a.file)}" download>${text}</a>
    (${esc(a.datasets)} dataset${a.datasets === 1 ? '' : 's'}, ${esc(megabytes(a.bytes))})`;
  if (!archives.some((a) => a.species)) {
    return `<ul>${archives.map((a) => `<li>${link(a, `All ${esc(a.label)} data`)}</li>`).join('')}</ul>`;
  }
  const species = [...new Set(archives.map((a) => a.species))];
  return `<ul>${species.map((sp) => `<li><i>${esc(sp)}</i>: ${archives.filter((a) => a.species === sp)
    .map((a) => link(a, esc(a.label))).join('; ')}</li>`).join('')}</ul>`;
}

// About page: the precomputed single-gene results, one pair of files per species where the build wrote several
// (older builds list no files: one pair, made on request).
function coexpressionDownloads(files) {
  const link = (f, text) => `<a href="api/downloads/${encodeURIComponent(f.file)}" download>${text}</a>${
    f.bytes ? ` (${esc(megabytes(f.bytes))})` : ''}`;
  const kinds = (list) => ({ genes: list.find((f) => f.kind === 'genes'),
    datasets: list.find((f) => f.kind === 'datasets') });
  const intro = `<p>Precomputed single-gene results for every gene, as gzipped tab-separated files: the top 100
    co-expressed genes of each gene (query, rank, co-expressed gene, score) and its top 100 most informative datasets
    (query, rank, dataset, weight in percent)${files && files.some((f) => f.species) ? ', by species of the query gene'
    : ''}:</p>`;
  if (!files || !files.some((f) => f.species)) {
    const k = kinds(files || [{ file: 'coexpression_genes.tsv.gz', kind: 'genes' },
      { file: 'coexpression_datasets.tsv.gz', kind: 'datasets' }]);
    return `${intro}<ul><li>${link(k.genes, 'Top 100 co-expressed genes')} of each gene</li>
      <li>${link(k.datasets, 'Top 100 most informative datasets')} for each gene</li></ul>`;
  }
  const species = [...new Set(files.map((f) => f.species))];
  return `${intro}<ul>${species.map((sp) => {
    const k = kinds(files.filter((f) => f.species === sp));
    return `<li><i>${esc(sp)}</i> (${esc(k.genes.genes.toLocaleString())} genes):
      ${link(k.genes, 'co-expressed genes')}, ${link(k.datasets, 'informative datasets')}</li>`;
  }).join('')}</ul>`;
}

// Full profile of one gene in one dataset: a labelled bar per condition (replaces SPELL's popup).
async function openProfile(dataset, gene) {
  const dialog = document.getElementById('profile');
  const body = dialog.querySelector('.profile-body');
  dialog.querySelector('.profile-title').innerHTML = `${esc(label(gene))}
    <span class="sub">${esc(gene.systematic)}</span>`;
  dialog.querySelector('.profile-dataset').innerHTML =
    `<a href="#/dataset/${dataset.id}">${titleHtml(dataset.title)}</a>`;
  body.innerHTML = '<p class="loading">Loading…</p>';
  if (!dialog.open) dialog.showModal();
  let data;
  try {
    data = await api(`api/datasets/${dataset.id}/expression?genes=${gene.id}&raw=true`);
  } catch (err) {
    body.innerHTML = `<p class="notice">${esc(err.message)}</p>`;
    return;
  }
  const row = data.rows[0];
  if (!row.values) {
    body.innerHTML = '<p class="notice">This gene was not measured in this dataset.</p>';
    return;
  }
  body.innerHTML = profileChart(data.conditions, row.values, row.raw);
}

function profileChart(conditions, values, raw) {
  const W = 680, ROW = 16, LABEL_W = 260, VALUE_W = 64, TOP = 22;
  const plotW = W - LABEL_W - VALUE_W - 16;
  const zero = LABEL_W + 8 + plotW / 2;
  const maxAbs = Math.max(1, ...values.filter((v) => v !== null).map(Math.abs));
  const x = (v) => zero + (v / maxAbs) * (plotW / 2);
  const H = TOP + conditions.length * ROW + 8;
  const short = (t) => (t.length > 42 ? `${t.slice(0, 41)}…` : t);
  const rows = conditions.map((cond, i) => {
    const y = TOP + i * ROW;
    const v = values[i];
    const tip = `${cond}: ${v === null ? 'no data' : `${v.toFixed(2)} from mean, value ${raw[i].toFixed(2)}`}`;
    const barEl = v === null ? '' : `<rect x="${Math.min(zero, x(v))}" y="${y + 3}" width="${Math.abs(x(v) - zero)}"
      height="${ROW - 6}" fill="${colour(v >= 0 ? 1 : -1)}"/>`;
    return `<g><title>${esc(tip)}</title>
      <text x="${LABEL_W}" y="${y + 12}" text-anchor="end" class="lbl">${esc(short(cond))}</text>${barEl}
      <text x="${W - 4}" y="${y + 12}" text-anchor="end" class="val">${v === null ? '—' : v.toFixed(2)}</text></g>`;
  }).join('');
  return `<p class="sub">Difference from the gene's mean in this dataset (log scale); hover a row for the
      stored value. ${conditions.length} conditions.</p>
    <svg class="profile-chart" viewBox="0 0 ${W} ${H}" width="100%" role="img"
      aria-label="Expression profile across ${conditions.length} conditions">
      <text x="${zero}" y="12" text-anchor="middle" class="axis">0</text>
      <text x="${zero - plotW / 2}" y="12" class="axis">−${maxAbs.toFixed(1)}</text>
      <text x="${zero + plotW / 2}" y="12" text-anchor="end" class="axis">+${maxAbs.toFixed(1)}</text>
      <line x1="${zero}" x2="${zero}" y1="${TOP - 4}" y2="${H - 4}" class="zero"/>
      ${rows}
    </svg>`;
}

// Standardize one gene's (already mean-centred) values so every dataset uses the same colour scale.
function zscores(values) {
  if (!values) return null;
  const present = values.filter((v) => v !== null);
  if (present.length < 2) return values.map(() => null);
  const sd = Math.sqrt(present.reduce((s, v) => s + v * v, 0) / present.length);
  return values.map((v) => (v === null ? null : sd > 0 ? v / sd : 0));
}

// Map one gene's mean-centred values to [-1, 1] for colouring, per display.scale.
function mapValues(values) {
  if (!values) return null;
  const clip = (v) => Math.max(-1, Math.min(1, v));
  if (display.scale === 'fold') return values.map((v) => (v === null ? null : clip(v / CLIP)));
  if (display.scale === 'rank') {
    const order = values.map((v, i) => [v, i]).filter(([v]) => v !== null).sort((a, b) => a[0] - b[0]);
    const out = values.map(() => null);
    const n = order.length;
    order.forEach(([, i], r) => { out[i] = n > 1 ? (2 * r) / (n - 1) - 1 : 0; });
    return out;
  }
  const z = zscores(values);
  return z.map((v) => (v === null ? null : clip(v / CLIP)));
}

function colour(t) {
  if (t === null || t === undefined) return 'rgb(150,150,150)';
  const { low, mid, high } = SCHEMES[display.scheme];
  const end = t < 0 ? low : high;
  const f = Math.min(1, Math.abs(t));
  const mix = (k) => Math.round(mid[k] + (end[k] - mid[k]) * f);
  return `rgb(${mix(0)},${mix(1)},${mix(2)})`;
}

const rampCss = () => `linear-gradient(90deg, ${colour(-1)}, ${colour(0)}, ${colour(1)})`;

// Listing mode: the query genes' expression in every dataset that measures them (SPELL's "Show Expression Levels").
async function showListing(query, filter = NO_FILTER) {
  document.getElementById('search-input').value = query;
  app.innerHTML = `<p class="loading">Loading expression of ${esc(query)}…</p>`;
  let r;
  try {
    const qs = `genes=${encodeURIComponent(query)}${filterQs({ ...filter, find: '' }, '&')}`;
    r = await api(`api/expression-listing?${qs}`);
  } catch (err) {
    app.innerHTML = `<p class="notice">${esc(err.message)}${isFiltered(filter) ?
      `. <a href="${listingHash(query)}">List all datasets</a>` : ''}</p>`;
    return;
  }
  const n = r.query.length;
  app.innerHTML = `
    <h1>Expression of</h1>
    <div class="chips">${r.query.map((g) => `<span class="chip" title="${esc(g.description)}">
      ${esc(label(g))}</span>`).join('')}</div>
    ${r.unknown.length ? `<p class="notice">Not found: ${r.unknown.map(esc).join(', ')}</p>` : ''}
    <p class="sub">${r.datasets.length} datasets measure ${n > 1 ? 'these genes' : 'this gene'}${
      filter.tags.length || filter.assay ? ` among the ${filterText({ ...filter, find: '' })}` : ''}.
      Datasets measuring the most query genes come first, then those where the genes vary most.
      No co-expression search is run;
      <a id="to-search" href="${searchHash(query, filter)}">search for co-expressed genes</a>.</p>
    ${tagFilterHtml('listing', filter)}
    <div class="ds-tools"><input type="search" id="listing-filter" aria-label="Find a dataset"
      placeholder="Find a dataset: title, author, or GEO / PubMed ID(s)…" value="${esc(filter.find)}"></div>
    <p class="sub" id="listing-count" hidden></p>
    <h2>Expression</h2>
    <div id="heatmaps"></div>
    <section><h2>Datasets</h2><div id="listing-grid"></div></section>`;
  const listingGrid = makeGrid(document.getElementById('listing-grid'), [
    { headerName: 'Dataset ID', field: 'id', hide: true },
    { headerName: 'GEO', field: 'geo_id', hide: true },
    { headerName: 'PubMed', field: 'pubmed_id', hide: true },
    { headerName: 'Dataset', field: 'title', flex: 1, minWidth: 260, cellRenderer: (c) => cell(
      `<div class="clamp1"><a href="#/dataset/${c.data.id}" title="${esc(plainTitle(c.value))}">${
          titleHtml(c.value)}</a></div>
       <span class="sub">${datasetMeta(c.data)}</span>`) },
    { headerName: 'Genes measured', field: 'genes_measured', width: 150, type: 'numericColumn',
      valueFormatter: (c) => `${c.value}/${n}` },
    { headerName: 'Conditions', field: 'num_conds', width: 120, type: 'numericColumn' },
    { headerName: 'Mean variance', field: 'variance', width: 140, type: 'numericColumn',
      valueFormatter: (c) => c.value.toFixed(3) },
  ], r.datasets);
  csvButton(document.getElementById('listing-grid').parentElement, listingGrid,
    `spell-next_${fileSlug(r.query)}_listing.csv`,
    ['id', 'title', 'geo_id', 'pubmed_id', 'genes_measured', 'num_conds', 'variance']);
  const heatmaps = document.getElementById('heatmaps');
  heatmapPager(heatmaps, r.datasets, r.query, n);
  tagFilter(filter, (f) => listingHash(query, f));
  // "Find a dataset": narrows both the heatmaps and the table, and carries over to a co-expression search.
  const apply = findBox('listing', r.datasets, (shown) => {
    listingGrid.setGridOption('rowData', shown);
    if (shown.length) heatmapPager(heatmaps, shown, r.query, n);
    else heatmaps.innerHTML = '<p class="sub">No dataset matches.</p>';
  }, (text) => {
    const f = { ...filter, find: text };
    history.replaceState(null, '', listingHash(query, f));
    document.getElementById('to-search').href = searchHash(query, f);
  });
  if (filter.find) apply();
}

async function showHelp() {
  app.innerHTML = '<p class="loading">Loading…</p>';
  const i = await api('api/info').catch(() => ({}));
  app.innerHTML = `<article class="doc">
    <h1>Help</h1>
    <h2>Searching</h2>
    <p>Type one or more gene names in the search box: standard names, systematic names or aliases
      (e.g. ${esc(CONFIG.mod.examples[0] || '')}), separated by spaces or commas (up to
      ${esc(i.max_query_genes || 50)} genes). If an alias matches several genes, you are asked to pick one.</p>
    <ul>
      <li><b>One gene</b>: results are precomputed and appear instantly.</li>
      <li><b>Several genes</b>: the search runs live and finds genes that share the expression pattern of the
        whole set. Pick genes you expect to act together; unrelated genes give weak results.</li>
    </ul>
    <h2>Reading the results</h2>
    <ul>
      <li><b>Score</b>: how strongly a gene is co-expressed with the query, summed over datasets (higher is
        stronger). Scores compare genes within one search, not across searches.</li>
      <li><b>Dataset weight</b>: how informative each dataset is for this query. For several genes it is how
        consistently the query genes are co-expressed in that dataset; for one gene, how much that gene varies.
        Weights add up to 100%.</li>
      <li><b>Heatmaps</b>: each row is a gene, each column a condition. Colours show expression relative to the
        gene's own average in that dataset (blue lower, red higher). Use Previous/Next to page through all
        listed datasets. Click a heatmap (or <i>Enlarge</i>) for a larger view with gene and condition names,
        which you can download as an image (PNG) or as the values behind it (TSV); click a row there to see that
        gene's full profile.</li>
      <li><b>GO enrichment</b>: Gene Ontology terms over-represented among the top 50 genes (hypergeometric test;
        Bonferroni-corrected p and false discovery rate). Terms whose genes from the list are identical to a
        higher-ranked term are listed under it as "also".</li>
    </ul>
    <h2>Restricting by assay or dataset tags</h2>
    <p>Each dataset records its assay (microarray or RNA-seq) and is tagged by topic (for example stress, heat
      shock, carbon utilization). On a results page open
      <i>Restrict the search to an assay or to datasets with these tags</i>, or choose an assay and tags on the
      <a href="#/datasets">Datasets</a> page and search there. A dataset is used if it is of the chosen assay
      and carries any selected tag. Tags are ${esc(MOD())} keywords, grouped by category; hover over a tag for its
      definition. <i>Sort</i> lists them by how many datasets carry them, or alphabetically. Text typed in the
      Datasets page filter (title words, an author, or a GEO or PubMed ID) restricts a search from that page too,
      to the datasets listed. A list of GEO series or PubMed IDs (e.g. <i>GSE302334 GSE301493</i> or
      <i>39565215 38124683</i>) picks every dataset with any of them, so you can search just the datasets you
      care about. On a results page, <i>Find a dataset in these results</i> narrows the datasets shown without
      searching again.
      Unlike the original SPELL, which searched every dataset and only hid the others from the list, the search
      itself is limited to the tagged datasets, so the gene ranking reflects only them.</p>
    <h2>Expression without a search</h2>
    <p>A listing shows your genes' expression in every dataset that measures them, without ranking other genes:
      use <i>Show the expression of the query genes only</i> on a results page, or go to
      <code>#/expression/${esc(CONFIG.mod.listing_example || CONFIG.mod.examples[0] || '')}</code>.
      Tags restrict listings too. <i>Find a dataset</i> narrows the heatmaps and table to datasets whose
      title, authors, journal, GEO ID or PubMed ID contain every word typed.</p>
    <h2>Display options</h2>
    <p>Above the heatmaps, <i>Scale</i> switches between standardized values (z-scores), log change from the
      gene's mean, and rank order; <i>Colours</i> offers blue/red, red/green and yellow/blue. Your choice is
      remembered in this browser.</p>
    <h2>Downloading</h2>
    <p>Each table has a <i>Download CSV</i> button that saves every row with unrounded values. Dataset pages offer
      the whole expression matrix as searched (after any log transform) as a tab-separated file.</p>
    <h2>Embedding results on other sites</h2>
    <p>Other pages can show a compact result in an iframe:
      <code>&lt;iframe src="${esc(new URL('embed', location.href).href)}?gene=${esc(encodeURIComponent((CONFIG.mod.examples[0] || '').split(' ')[0]))}&amp;genes=10&amp;sets=5"&gt;&lt;/iframe&gt;</code>
      (<code>genes</code>: co-expressed genes shown, <code>sets</code>: datasets shown).</p>
    <h2>Usage logging</h2>
    <p>Searches are logged by month (date, time, search type, query genes and tags) to report usage. No IP
      addresses or other personal data are recorded.</p>
    <h2>How results differ from the original SPELL</h2>
    <ul>
      <li>Correlations are computed in double precision. The original computed them in single precision with a
        formula that loses accuracy for some genes, which could change rankings.</li>
      <li>Data files are read correctly: empty cells no longer shift values into the wrong condition, and two
        datasets that were listed twice are counted once.</li>
      <li>Datasets stored without a log transform are log-transformed before searching
        (${esc((i.qc_scales || {}).ratio ?? '?')} of ratios, ${esc((i.qc_scales || {}).intensity ?? '?')} of
        intensities or counts). ${esc(i.qc_flagged ?? '?')} datasets are flagged for curator review on their
        dataset pages.</li>
      <li>GO enrichment uses current GO and ${esc(MOD())} annotations${multiSpecies() ?
        ', with each species tested against its own annotated genes' : ''}.</li>
    </ul>
  </article>`;
}

const megabytes = (n) => (n >= 1e9 ? `${(n / 1e9).toFixed(1)} GB` : `${Math.max(1, Math.round(n / 1e6))} MB`);

async function showAbout() {
  app.innerHTML = '<p class="loading">Loading…</p>';
  const i = await api('api/info').catch(() => ({ versions: {} }));
  const v = i.versions || {};
  const archives = i.data_archives || [];
  const titleSearch = 'https://pubmed.ncbi.nlm.nih.gov/?term=' + encodeURIComponent(
    'Exploring the functional landscape of gene expression: directed search of large microarray compendia');
  app.innerHTML = `<article class="doc">
    <h1>About ${esc(CONFIG.mod.site_title || 'SPELL')}</h1>
    <p>SPELL (Serial Pattern of Expression Levels Locator) is a query-driven search engine for large gene
      expression compendia. Given a set of query genes, it weights each dataset by how well the query genes are
      co-expressed in it, then ranks every other gene by its weighted correlation with the query. Negative
      correlations are treated as no correlation. This version re-implements SPELL in Python with a new web
      interface for ${esc(CONFIG.mod.name)}, hosted by the Alliance of Genome Resources.</p>
    <h2>Citation</h2>
    <p>The SPELL algorithm is described in: Hibbs MA, et al. Exploring the functional landscape of gene
      expression: directed search of large microarray compendia. <i>Bioinformatics</i>, 2007.
      <a href="${titleSearch}" target="_blank" rel="noopener">Find on PubMed ↗</a></p>
    <h2>Data</h2>
    <dl class="meta">
      <dt>Expression datasets</dt><dd>${esc(i.datasets ?? '—')} (${esc(i.conditions ?? '—')} conditions), from
        ${esc(MOD())} SPELL; ${esc(i.datasets_with_metadata ?? '—')} with publication details${
        i.datasets_display_only ? `; plus ${esc(i.datasets_display_only)} datasets shown for reference without ` +
        'expression data' : ''}</dd>
      ${multiSpecies() ? `<dt>Species</dt><dd>${CONFIG.species.map(esc).join(', ')}</dd>` : ''}
      <dt>Genes</dt><dd>${esc(i.genes ?? '—')}; names, aliases and descriptions from ${esc(MOD())}</dd>
      <dt>Gene Ontology</dt><dd>${esc(v.go_ontology || '—')}</dd>
      <dt>GO annotations</dt><dd>${esc(MOD())}, ${esc(v.go_annotations || '—')}</dd>
    </dl>
    ${i.precomputed || archives.length ? '<h2>Downloads</h2>' : ''}
    ${archives.length ? `<p>Expression data of all datasets searched, as .tar.gz archives of the data files as
      loaded (PCL format) with a table of dataset details (datasets.tsv). Updated with every data
      release${i.built ? `; this one was built ${esc(i.built.slice(0, 10))}` : ''}.</p>
    ${archiveList(archives)}` : ''}
    ${i.precomputed ? coexpressionDownloads(i.coexpression_downloads) : ''}
    ${i.precomputed || archives.length ? `<p class="sub">Each dataset's expression data can be downloaded from its
      dataset page.</p>` : ''}
    <h2>Credits</h2>
    <p>The original SPELL was developed by the Troyanskaya lab at Princeton University and the Hibbs lab at The
      Jackson Laboratory, and was run by SGD (spell.yeastgenome.org) and WormBase (spell.wormbase.org).
      ${CONFIG.mod.contact ? `Questions about this site:
      <a href="mailto:${esc(CONFIG.mod.contact)}">${esc(CONFIG.mod.contact)}</a>.` : ''}</p>
  </article>`;
}

async function showDatasets(filter = NO_FILTER) {
  app.innerHTML = '<p class="loading">Loading datasets…</p>';
  let datasets, tags, assays;
  try {
    [datasets, tags, assays] = await Promise.all([api('api/datasets'), allTags(), allAssays()]);
  } catch (err) {
    app.innerHTML = `<p class="notice">${esc(err.message)}</p>`;
    return;
  }
  const selected = new Set(filter.tags);
  const speciesFilter = () => (document.getElementById('ds-species') || { value: '' }).value;
  const assayFilter = () => (document.getElementById('ds-assay') || { value: '' }).value;
  const findText = () => (document.getElementById('ds-filter') || { value: '' }).value.trim();
  const current = () => ({ tags: [...selected], assay: assayFilter(), find: findText() });
  app.innerHTML = `
    <h1>Datasets</h1>
    <p class="sub">${datasets.filter((d) => !d.display_only).length} expression datasets${
      datasets.some((d) => d.display_only) ? `, plus ${datasets.filter((d) => d.display_only).length} shown for ` +
      'reference only (marked display only)' : ''}. Pick tags to list matching datasets (a dataset
      matches if it carries any selected tag), then search genes within them.</p>
    <div class="tag-picker" id="ds-tags"></div>
    <div class="ds-tools">
      ${assaySelect('ds-assay', assays, filter.assay)}
      ${multiSpecies() ? `<select id="ds-species" aria-label="Species"><option value="">All species</option>${
        CONFIG.species.map((sp) => `<option>${esc(sp)}</option>`).join('')}</select>` : ''}
      <input type="search" id="ds-filter" aria-label="Filter datasets" value="${esc(filter.find)}"
        placeholder="Filter by title, author, or GEO / PubMed ID(s)…">
      <form id="ds-search" class="search">
        <input type="search" id="ds-genes" placeholder="Gene name(s) to search in the selected datasets"
          aria-label="Genes to search in the selected datasets">
        <button type="submit">Search</button>
      </form>
    </div>
    <p class="sub" id="ds-count"></p>
    <div id="ds-grid"></div>`;
  const grid = agGrid.createGrid(document.getElementById('ds-grid'), {
    theme: GRID_THEME,
    rowData: datasets,
    columnDefs: [
      { headerName: 'Dataset', field: 'title', flex: 2, minWidth: 280,
        comparator: (a, b) => plainTitle(a).localeCompare(plainTitle(b)), cellRenderer: (c) => cell(
        `<div class="clamp1"><a href="#/dataset/${c.data.id}" title="${esc(plainTitle(c.value))}">${
          titleHtml(c.value)}</a></div>
         <span class="sub">${c.data.display_only ? '<span class="flag" title="No expression data in SPELL; not used ' +
           'in searches">display only</span> ' : ''}${
           esc([c.data.first_author, c.data.year, c.data.journal].filter(Boolean).join(' · '))}</span>`) },
      { headerName: 'GEO', field: 'geo_id', width: 120 },
      { headerName: 'PubMed', field: 'pubmed_id', width: 120, cellRenderer: (c) => cell(c.value ?
        `<a href="https://pubmed.ncbi.nlm.nih.gov/${c.value}/" target="_blank" rel="noopener">${c.value}</a>` : '') },
      { headerName: 'Species', field: 'species', width: 170, hide: !multiSpecies() },
      { headerName: 'Year', field: 'year', width: 90, type: 'numericColumn' },
      { headerName: 'Conditions', field: 'num_conds', width: 120, type: 'numericColumn' },
      { headerName: 'Genes', field: 'num_genes', width: 100, type: 'numericColumn' },
      { headerName: 'Assay', field: 'assay', width: 150, cellRenderer: (c) => cell(`${esc(c.value || '—')}${
        c.data.value_type ? `<br><span class="sub">${esc(c.data.value_type)}</span>` : ''}`) },
      { headerName: 'Tags', field: 'tags', flex: 1, minWidth: 180, sortable: false,
        valueFormatter: (c) => c.value.join(', '),
        cellRenderer: (c) => cell(`<div class="clamp">${c.value.map(esc).join(', ') || '—'}</div>`) },
      { headerName: 'QC', field: 'warnings', width: 80, sortable: true,
        valueFormatter: (c) => (c.value ? 'review' : ''),
        cellRenderer: (c) => cell(c.value ? `<span class="flag" title="${esc(c.value)}">review</span>` : '') },
    ],
    defaultColDef: { sortable: true, resizable: true, suppressMovable: true },
    pagination: true,
    paginationPageSize: 10,
    paginationPageSizeSelector: [10, 25, 50, 100],
    domLayout: 'autoHeight',
    rowHeight: 60,
    suppressCellFocus: true,
    enableCellTextSelection: true,
    isExternalFilterPresent: () => selected.size > 0 || speciesFilter() !== '' || assayFilter() !== ''
      || findText() !== '',
    doesExternalFilterPass: (node) => (selected.size === 0 || node.data.tags.some((t) => selected.has(t)))
      && (speciesFilter() === '' || node.data.species === speciesFilter())
      && (assayFilter() === '' || node.data.assay === assayFilter())
      && (findText() === '' || datasetMatches(node.data, findText())),
    onModelUpdated: (e) => {
      document.getElementById('ds-count').textContent =
        `${e.api.getDisplayedRowCount()} of ${datasets.length} datasets shown`;
    },
  });
  const filterChanged = () => {
    grid.onFilterChanged();
    history.replaceState(null, '', `#/datasets${filterQs(current())}`);
  };
  tagPicker(document.getElementById('ds-tags'), tags, selected, filterChanged);
  const speciesBox = document.getElementById('ds-species');
  if (speciesBox) speciesBox.addEventListener('change', () => grid.onFilterChanged());
  const assayBox = document.getElementById('ds-assay');
  if (assayBox) assayBox.addEventListener('change', filterChanged);
  let findTimer = null;
  document.getElementById('ds-filter').addEventListener('input', () => {
    clearTimeout(findTimer);
    findTimer = setTimeout(filterChanged, 200);
  });
  document.getElementById('ds-search').addEventListener('submit', (e) => {
    e.preventDefault();
    const q = document.getElementById('ds-genes').value.trim();
    if (q) location.hash = searchHash(q, current());
  });
}

async function showDataset(id) {
  app.innerHTML = '<p class="loading">Loading dataset…</p>';
  let d;
  try {
    d = await api(`api/datasets/${id}`);
  } catch (err) {
    app.innerHTML = `<p class="notice">${esc(err.message)}</p>`;
    return;
  }
  const extLink = (url, text) => `<a href="${esc(url)}" target="_blank" rel="noopener">${esc(text)} ↗</a>`;
  const links = [
    d.geo_id && extLink(`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${d.geo_id}`, d.geo_id),
    d.pubmed_id && extLink(`https://pubmed.ncbi.nlm.nih.gov/${d.pubmed_id}/`, `PubMed ${d.pubmed_id}`),
    ...(d.links || []).filter((l) => !(d.geo_id && l.url.includes(`acc=${d.geo_id}`)))
      .map((l) => extLink(l.url, l.label)),
  ].filter(Boolean).join(' · ');
  const display = Boolean(d.display_only);
  const notSearched = display ? 'Shown for reference: SPELL has no expression data for this dataset, so it is not ' +
    'used in searches.' : (d.num_conds < 5 ? `Only ${d.num_conds} condition${d.num_conds === 1 ? '' : 's'}: ` +
    'datasets need at least 5 to be used in searches, so this one is listed but not searched.' : '');
  app.innerHTML = `
    <p><a href="javascript:history.back()">← Back</a></p>
    <h1>${titleHtml(d.title)}</h1>
    <p class="sub">${esc(d.authors || d.first_author || '')}${d.journal ? ' · ' + esc(d.journal) : ''}
      ${d.year ? ' · ' + esc(d.year) : ''}</p>
    ${d.has_metadata ? '' : '<p class="notice">Publication details for this dataset are not yet loaded.</p>'}
    ${notSearched ? `<p class="notice">${esc(notSearched)}</p>` : ''}
    <dl class="meta">
      <dt>Links</dt><dd>${links || '—'}</dd>
      ${display ? '' : `<dt>Conditions</dt><dd>${d.num_conds}</dd>
      <dt>Genes measured</dt><dd>${d.num_genes}</dd>`}
      <dt>Assay</dt><dd>${d.assay ? `<a href="#/datasets?assay=${encodeURIComponent(d.assay)}">${esc(d.assay)}</a>`
        : '—'}</dd>
      ${d.value_type ? `<dt>Values</dt><dd>${esc(d.value_type)}</dd>` : ''}
      <dt>Tags</dt><dd id="ds-tag-list">${(d.tags || '').split('|').filter(Boolean).map((t) =>
        `<a href="#/datasets?tags=${encodeURIComponent(t)}">${esc(t)}</a>`).join(', ') || '—'}</dd>
      <dt>File</dt><dd>${esc(d.filename)}</dd>
      ${display ? '' : `<dt>Download</dt><dd><a href="api/datasets/${d.id}/download" download>Expression data as
        searched (tab-separated)</a></dd>`}
    </dl>
    ${d.qc ? qcSection(d.qc) : ''}
    ${d.description ? `<h2>Summary</h2><p>${titleHtml(d.description)}</p>` : ''}
    ${d.conditions.length ? `<h2>Conditions</h2>
    <ol class="conds">${d.conditions.map((c) => `<li>${esc(c)}</li>`).join('')}</ol>` : ''}`;
  // Add each tag's definition and a link to its keyword page, when the keyword list provides them.
  allTags().then((all) => {
    const info = new Map(all.map((t) => [t.tag, t]));
    const box = document.getElementById('ds-tag-list');
    if (!box) return;
    box.innerHTML = (d.tags || '').split('|').filter(Boolean).map((t) => {
      const k = info.get(t) || {};
      return `<a href="#/datasets?tags=${encodeURIComponent(t)}"${k.definition ? ` title="${esc(k.definition)}"` : ''}>
        ${esc(t)}</a>${k.link ? ` <a class="sub" href="${esc(k.link)}" target="_blank" rel="noopener"
        title="${esc(MOD())} keyword page">↗</a>` : ''}`;
    }).join(', ') || '—';
  }).catch(() => {});
}

function qcSection(qc) {
  const split = (s) => (s || '').split('; ').filter(Boolean);
  const actions = split(qc.actions);
  const warnings = split(qc.warnings);
  const fmt = (v) => (v === null || v === undefined ? '—' : v.toFixed(2));
  return `<h2>Data quality</h2>
    ${warnings.map((w) => `<p class="notice">${esc(w)}</p>`).join('')}
    <dl class="meta">
      <dt>Value scale</dt><dd>${esc(qc.scale)}</dd>
      <dt>Processing</dt><dd>${actions.length ? actions.map(esc).join('; ') : 'none (values used as published)'}</dd>
      <dt>Condition shift</dt><dd>${fmt(qc.cond_median_spread)} (largest difference between condition medians)</dd>
      <dt>Baseline co-expression</dt><dd>${fmt(qc.z_mean_after)} mean Fisher z over all gene pairs
        ${qc.z_mean_before !== qc.z_mean_after ? `(${fmt(qc.z_mean_before)} before processing)` : ''}</dd>
    </dl>`;
}

document.getElementById('search-form').addEventListener('submit', (ev) => {
  ev.preventDefault();
  const q = document.getElementById('search-input').value.trim();
  if (q) location.hash = `#/search/${encodeURIComponent(q)}`;
});
// Alliance theme: the MOD's logo, the site title, the badge and the data version (the build date) in the header.
function showMasthead(title) {
  document.body.classList.toggle('theme-alliance', (CONFIG.mod.theme || 'alliance') === 'alliance');
  document.querySelector('.agr-title').textContent = title;
  const beta = document.querySelector('.agr-beta');
  beta.textContent = CONFIG.mod.badge || '';
  beta.hidden = !CONFIG.mod.badge;
  if (CONFIG.mod.logo) {
    const link = document.getElementById('mod-logo-link');
    const logo = document.getElementById('mod-logo');
    logo.src = CONFIG.mod.logo;
    logo.alt = MOD();
    if (CONFIG.mod.homepage) {
      link.href = CONFIG.mod.homepage;
      link.target = '_blank';
      link.rel = 'noopener';
    }
    link.hidden = false;
  }
  api('api/info').then((i) => {
    if (!i.built) return;
    document.querySelector('.agr-dv-value').textContent = i.built.slice(0, 10);
    document.querySelector('.agr-dataversion').hidden = false;
  }).catch(() => {});
}

window.addEventListener('hashchange', route);

(async () => {
  try {
    CONFIG = await api('api/config');
  } catch (err) { /* keep defaults; pages still work without branding */ }
  const badge = document.querySelector('.badge');
  badge.textContent = CONFIG.mod.badge || '';
  badge.hidden = !CONFIG.mod.badge;
  const title = CONFIG.mod.site_title || 'SPELL';
  document.title = title;
  // "SGD SPELL": the MOD's name, then SPELL in the accent colour.
  document.querySelector('.brand').innerHTML = title.endsWith(' SPELL')
    ? `${esc(title.slice(0, -6))} <span>SPELL</span>` : esc(title);
  showMasthead(title);
  const ex = CONFIG.mod.examples || [];
  if (ex.length) {
    document.getElementById('search-input').placeholder = `Gene name(s), e.g. ${ex[0]}${ex[3] ? ' or ' + ex[3] : ''}`;
  }
  route();
})();
