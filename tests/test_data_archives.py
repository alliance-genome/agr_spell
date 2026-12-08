"""Downloadable expression archives: one .tar.gz per assay, microarrays split by channel count, and per species
where a MOD has several."""
import csv
import io
import json
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest

from conftest import make_toy_raw
from spell_next import validate


def add_channels(raw, channels):
    """Add a channels column to the toy dataset table: {filename: '1' or '2'}."""
    path = raw / 'meta' / 'datasets.tsv'
    rows = list(csv.DictReader(path.open(), delimiter='\t'))
    cols = list(rows[0]) + ['channels']
    with path.open('w', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows({**r, 'channels': channels.get(r['filename'], '')} for r in rows)


@pytest.fixture(scope='module')
def built(tmp_path_factory):
    raw = make_toy_raw(tmp_path_factory.mktemp('raw'))
    (raw / 'mod.toml').write_text((raw / 'mod.toml').read_text() + '\n[build]\ndata_archives = true\n')
    add_channels(raw, {'A_set1.pcl': '2'})             # B_set1.pcl, the other microarray, has no channel count
    out = tmp_path_factory.mktemp('out')
    subprocess.run([sys.executable, '-m', 'spell_next.build', str(raw), str(out), '--workers', '2'],
                   check=True, capture_output=True, text=True)
    return raw, out


@pytest.fixture(scope='module')
def client(built, tmp_path_factory):
    from fastapi.testclient import TestClient

    from spell_next import api
    saved = api.DATA_DIR, api.LOG_DIR
    api.DATA_DIR, api.LOG_DIR = Path(built[1]), str(tmp_path_factory.mktemp('logs'))
    with TestClient(api.app) as c:
        yield c
    api.DATA_DIR, api.LOG_DIR = saved


def test_one_archive_per_species_assay_and_channel_count(built):
    raw, out = built
    manifest = json.loads((out / 'downloads' / 'manifest.json').read_text())
    assert [(a['file'], a['species'], a['label'], a['datasets']) for a in manifest] == [
        ('tm_Alpha_worm_2-channel_microarray.tar.gz', 'Alpha worm', '2-channel microarray', 1),
        ('tm_Alpha_worm_RNA-seq.tar.gz', 'Alpha worm', 'RNA-seq', 1),
        ('tm_Beta_worm_microarray.tar.gz', 'Beta worm', 'microarray', 1),
        ('tm_Beta_worm_RNA-seq.tar.gz', 'Beta worm', 'RNA-seq', 1)]
    stem = 'tm_Alpha_worm_RNA-seq'
    with tarfile.open(out / 'downloads' / (stem + '.tar.gz')) as tar:
        assert sorted(tar.getnames()) == [stem + '/A_set0.pcl', stem + '/README.txt', stem + '/datasets.tsv']
        readme = tar.extractfile(stem + '/README.txt').read().decode()
        assert readme.startswith('TM SPELL expression data: Alpha worm RNA-seq\n')
        assert 'the 1 Alpha worm RNA-seq dataset searched by TM SPELL' in readme.replace('\n', ' ')
        assert tar.extractfile(stem + '/A_set0.pcl').read() == (raw / 'expression' / 'A_set0.pcl').read_bytes()
        table = list(csv.DictReader(io.StringIO(tar.extractfile(stem + '/datasets.tsv').read().decode()),
                                    delimiter='\t'))
    assert [(r['filename'], r['geo_id'], r['species'], r['value_type'], r['conditions']) for r in table] == [
        ('A_set0.pcl', 'GSE9001', 'Alpha worm', 'log2 TPM', '10')]
    assert 'channels' in table[0]
    assert '    species        species of most' in readme and 'channels       1 or 2' in readme
    assert 'processed by TM curators' in readme


def test_archives_are_listed_and_served(client):
    info = client.get('/api/info').json()
    assert [(a['species'], a['label']) for a in info['data_archives']] == [
        ('Alpha worm', '2-channel microarray'), ('Alpha worm', 'RNA-seq'), ('Beta worm', 'microarray'),
        ('Beta worm', 'RNA-seq')]
    assert info['built']
    r = client.get('/api/downloads/data/tm_Alpha_worm_2-channel_microarray.tar.gz')
    assert r.status_code == 200 and r.headers['content-type'] == 'application/gzip'
    with tarfile.open(fileobj=io.BytesIO(r.content)) as tar:
        assert 'tm_Alpha_worm_2-channel_microarray/A_set1.pcl' in tar.getnames()
    assert client.get('/api/downloads/data/other.tar.gz').status_code == 404
    assert client.get('/api/downloads/data/..%2Fspell.sqlite').status_code == 404


def test_validate_warns_about_microarrays_without_channels(built):
    raw, _ = built
    messages = [i.message for i in validate.validate(str(raw), 1).warnings]
    assert any(m.startswith('1 microarray datasets have no channels') and 'B_set1.pcl' in m for m in messages)


def test_no_archives_unless_configured(tmp_path):
    raw = make_toy_raw(tmp_path / 'raw')
    out = tmp_path / 'out'
    subprocess.run([sys.executable, '-m', 'spell_next.build', str(raw), str(out), '--workers', '1'],
                   check=True, capture_output=True, text=True)
    assert not (out / 'downloads' / 'manifest.json').exists()


def test_archives_without_channels_column(tmp_path):
    """A MOD without channel counts (WormBase) gets no channels column; the README names the site and assays."""
    raw = make_toy_raw(tmp_path / 'raw')
    config = (raw / 'mod.toml').read_text().replace('name = "Test MOD"', 'name = "TestBase"')
    (raw / 'mod.toml').write_text(config + '\n[build]\ndata_archives = true\n')
    out = tmp_path / 'out'
    subprocess.run([sys.executable, '-m', 'spell_next.build', str(raw), str(out), '--workers', '1'],
                   check=True, capture_output=True, text=True)
    with tarfile.open(out / 'downloads' / 'tm_Beta_worm_microarray.tar.gz') as tar:
        readme = tar.extractfile('tm_Beta_worm_microarray/README.txt').read().decode()
        header = tar.extractfile('tm_Beta_worm_microarray/datasets.tsv').read().decode().split('\n', 1)[0]
    assert 'channels' not in header.split('\t') and 'species' in header.split('\t')
    assert readme.startswith('TestBase SPELL expression data: Beta worm microarray\n')
    assert 'channels' not in readme and 'processed by TestBase curators' in readme
    assert '    assay          microarray or RNA-seq\n' in readme


def test_one_species_archives_are_grouped_by_assay_only():
    """SGD: one species, so archives are by assay (and channel count) as before."""
    from types import SimpleNamespace

    from spell_next.build import archive_groups
    comp = SimpleNamespace(datasets=[SimpleNamespace(id=i, filename='f%d' % i) for i in range(4)])
    meta = {'f0': {'assay': 'RNA-seq'}, 'f1': {'assay': 'microarray', 'channels': 1},
            'f2': {'assay': 'microarray', 'channels': 2}, 'f3': {'assay': 'RNA-seq'}}
    groups = archive_groups(comp, meta, ['microarray', 'RNA-seq'], {i: 'Yeast' for i in range(4)})
    assert [(key, [d.id for d in members]) for key, members in groups] == [
        ((None, 'microarray', 2), [2]), ((None, 'microarray', 1), [1]), ((None, 'RNA-seq', None), [0, 3])]
