import pandas as pd
import pytest

from apps.api.contracts.bundle import (
    BUNDLE_SUFFIXES, LAYER_DIR_FILES, LayerBundle, bundle_paths_for, find_bundle,
    read_bundle, read_layer_dir, sha256_file, write_bundle, write_layer_dir,
)
from apps.api.contracts.layers import ContractError
from tests.contract_fixtures import good_layer


def _bundle(layer="protein"):
    return LayerBundle(*good_layer(layer))


def test_roundtrip_identical(tmp_path):
    b = _bundle()
    paths = write_bundle(b, tmp_path / "s")
    assert set(paths) == set(BUNDLE_SUFFIXES)
    r = read_bundle(find_bundle(tmp_path))
    assert r.meta == b.meta
    pd.testing.assert_frame_equal(r.lfc, b.lfc, check_names=False)
    pd.testing.assert_frame_equal(r.padj, b.padj, check_names=False)
    pd.testing.assert_frame_equal(r.feature_md, b.feature_md)
    assert "P2;P3" in list(r.lfc.index)
    assert r.lfc.index.name == "feature_id"
    assert r.lfc.isna().to_numpy().sum() == 1
    assert bundle_paths_for(paths["lfc"]) == paths
    assert len(sha256_file(paths["meta"])) == 64


def test_roundtrip_layer_dir_all_layers(tmp_path):
    for layer in ("protein", "phospho", "rna"):
        b = _bundle(layer)
        write_layer_dir(b, tmp_path / layer)
        assert {p.name for p in (tmp_path / layer).iterdir()} == set(LAYER_DIR_FILES.values())
        assert read_layer_dir(tmp_path / layer).meta == b.meta


def test_write_refuses_invalid(tmp_path):
    meta, lfc, padj, md = good_layer()
    padj = padj.copy()
    padj.iloc[0, 1] = 2.0
    with pytest.raises(ContractError):
        write_bundle(LayerBundle(meta, lfc, padj, md), tmp_path / "x")
    with pytest.raises(ContractError):
        write_layer_dir(LayerBundle(meta, lfc, padj, md), tmp_path / "d")
    assert not (tmp_path / "d").exists()


def test_find_bundle_none_and_multiple(tmp_path):
    with pytest.raises(FileNotFoundError, match="No"):
        find_bundle(tmp_path)
    write_bundle(_bundle(), tmp_path / "a")
    write_bundle(_bundle(), tmp_path / "b")
    with pytest.raises(FileNotFoundError, match="Multiple"):
        find_bundle(tmp_path)


def test_write_layer_dir_refuses_existing(tmp_path):
    (tmp_path / "L").mkdir()
    with pytest.raises(FileExistsError):
        write_layer_dir(_bundle(), tmp_path / "L")


def test_read_rejects_tampered_padj(tmp_path):
    paths = write_bundle(_bundle(), tmp_path / "s")
    df = pd.read_csv(paths["padj"], index_col=0, dtype={0: str})
    df.iloc[0, 1] = 2.0
    df.to_csv(paths["padj"], index_label="feature_id", na_rep="")
    with pytest.raises(ContractError):
        read_bundle(paths)
