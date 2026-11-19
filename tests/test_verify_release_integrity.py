"""Tamper and completeness checks for versioned release manifests."""
import json
from pathlib import Path

import pytest

from hpc_storage.scripts.verify_release_integrity import verify_release_integrity


@pytest.fixture
def release(tmp_path):
    # Test fixture mimics output created by generate_manifest.py.
    import hashlib
    root = tmp_path / 'results/PROJECT001/DATASET001/ANALYSIS001/v0.1.0'
    (root / 'tables').mkdir(parents=True)
    file_path = root / 'tables/data.tsv'
    file_path.write_text('feature\tvalue\nP25963\t1.0\n')
    digest = hashlib.sha256(file_path.read_bytes()).hexdigest()
    size = file_path.stat().st_size
    manifest = {
        'analysis_directory': str(root),
        'project_id': 'PROJECT001', 'dataset_id': 'DATASET001',
        'analysis_id': 'ANALYSIS001', 'pipeline_version': 'v0.1.0',
        'total_files': 1, 'total_size_bytes': size,
        'files': [{'path': 'tables/data.tsv', 'size_bytes': size, 'sha256': digest}],
    }
    (root / 'run_manifest.json').write_text(json.dumps(manifest))
    (root / 'checksums.sha256').write_text(f'{digest}  tables/data.tsv\n')
    return root


def test_valid_release(release):
    assert verify_release_integrity(release) == []


def test_corrupted_release(release):
    (release / 'tables/data.tsv').write_text('modified contents\n')
    assert any('SHA-256 mismatch' in e for e in verify_release_integrity(release))


def test_deleted_file(release):
    (release / 'tables/data.tsv').unlink()
    assert any('missing from disk' in e for e in verify_release_integrity(release))


def test_extra_file(release):
    (release / 'tables/extra.tsv').write_text('unregistered\n')
    assert any('Unregistered' in e for e in verify_release_integrity(release))


def test_duplicate_manifest_path(release):
    path = release / 'run_manifest.json'
    manifest = json.loads(path.read_text())
    manifest['files'].append(dict(manifest['files'][0]))
    path.write_text(json.dumps(manifest))
    assert any('Duplicate' in e for e in verify_release_integrity(release))


def test_path_traversal(release):
    path = release / 'run_manifest.json'
    manifest = json.loads(path.read_text())
    manifest['files'][0]['path'] = '../outside'
    path.write_text(json.dumps(manifest))
    assert any('Unsafe' in e for e in verify_release_integrity(release))


def test_checksum_manifest_mismatch(release):
    (release / 'checksums.sha256').write_text('a' * 64 + '  tables/data.tsv\n')
    assert any('differs from manifest' in e for e in verify_release_integrity(release))


def test_symlink_rejected(release, tmp_path):
    external = tmp_path / 'external.tsv'
    external.write_text('outside\n')
    (release / 'tables/external.tsv').symlink_to(external)
    assert any('Symbolic link' in e for e in verify_release_integrity(release))
