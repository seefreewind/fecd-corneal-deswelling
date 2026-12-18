"""Validate the curated archive without numerical integration."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_frozen_prior():
    assert hashlib.sha256((ROOT / 'data/parameters_prior.json').read_bytes()).hexdigest() == (
        'a3f1e01690414c25a305c31468c01870c6b3ab037b303dcef307229f31a2b511'
    )


def test_figure_numerical_sources_preserved():
    sources = json.loads((ROOT / 'reports/phase4r3/figure_source_hashes.json').read_text())
    for name, digest in sources.items():
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest


def test_corrected_sobol_replicates():
    files = sorted((ROOT / 'reports/phase3r').glob('corrected_sobol_N512_*.json'))
    assert len(files) == 8
    for path in files:
        rows = json.loads(path.read_text())
        assert len(rows) == 2560
        assert all(r['protocol_minutes'] == [0, 5, 10, 15, 20] for r in rows)


def test_complete_figures_tables_and_metadata():
    for n in range(1, 6):
        for ext in ['pdf', 'svg', 'png']:
            files = list((ROOT / 'figures').glob(f'fig{n}_*.{ext}'))
            assert len(files) == 1 and files[0].stat().st_size > 0
    for n in range(1, 5):
        for ext in ['md', 'csv', 'tex']:
            files = list((ROOT / 'tables').glob(f'table{n}_*.{ext}'))
            assert len(files) == 1 and files[0].stat().st_size > 0
    meta = json.loads((ROOT / '.zenodo.json').read_text())
    assert meta['license'] == 'cc-by-4.0'
    assert len(meta['creators']) == 4
