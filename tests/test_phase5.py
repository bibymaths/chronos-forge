"""Phase 5 tests: schema-2.0 study assembly from protein/phospho/rna bundles."""

import hashlib
import itertools
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from apps.api.contracts.bundle import LayerBundle, write_bundle  # noqa: E402
from apps.api.contracts.layers import LAYER_IDS, ContractError  # noqa: E402
from apps.api.scripts.ingest_study import (  # noqa: E402
    LegacyLayerError,
    main,
    prepare_study_dir,
    validate_matrix,
)
from tests.contract_fixtures import _feature_md, good_layer  # noqa: E402

DEFAULT_IDS = {"protein": "P25963", "phospho": "Q04206_S536", "rna": "ENSG00000100906"}


def _bundle_dir(tmp, layer_id, ids=None, tps=("T0", "T60"), unit="minutes", tvals=None):
    """Write a valid ETL-style bundle into tmp/<layer_id>_in and return the dir."""
    ids = list(ids or [DEFAULT_IDS[layer_id]])
    tvals = tvals or [float(t.lstrip("T")) for t in tps]
    meta, _, _, _ = good_layer(
        layer_id, time_unit=unit, timepoints=tps, time_values=tvals,
        source_contrast_labels={t: (None if i == 0 else f"{t}_vs_{tps[0]}") for i, t in enumerate(tps)},
        baseline_label=tps[0],
    )
    lfc = pd.DataFrame({f"logFC_{t}": [0.0 if i == 0 else 1.0] * len(ids) for i, t in enumerate(tps)},
                       index=pd.Index(ids))
    padj = pd.DataFrame({f"padj_{t}": [1.0 if i == 0 else 0.01] * len(ids) for i, t in enumerate(tps)},
                        index=pd.Index(ids))
    d = Path(tmp) / f"{layer_id}_in"
    write_bundle(LayerBundle(meta, lfc, padj, _feature_md(layer_id, ids)), d / layer_id)
    return d


def _subsets():
    return [c for n in (1, 2, 3) for c in itertools.combinations(LAYER_IDS, n)]


@pytest.mark.parametrize("subset", _subsets(), ids=lambda s: "+".join(s))
def test_all_layer_combinations(tmp_path, subset):
    kw = {f"{l}_dir": _bundle_dir(tmp_path, l) for l in subset}
    root = prepare_study_dir("S1", tmp_path / "studies", **kw)
    for l in subset:
        for f in ("logFC_matrix.csv", "padj_matrix.csv", "feature_metadata.tsv", "layer.json"):
            assert (root / l / f).is_file()
    for l in set(LAYER_IDS) - set(subset):
        assert not (root / l).exists()
    assert not (root / "ms").exists()
    data = json.loads((root / "study.json").read_text())
    assert set(data["layers"]) == set(subset)
    assert data["schema_version"] == "2.0"
    assert "ms" not in data["layers"]
    assert data["integration"]["status"] == "not_assessed"
    assert data["combined"]["integrated"] is False


def test_ms_dir_hard_error(tmp_path):
    with pytest.raises(LegacyLayerError, match="--protein-dir"):
        prepare_study_dir("S", tmp_path / "s", ms_dir=tmp_path)
    with pytest.raises(LegacyLayerError, match="ms_dir is no longer supported"):
        main(["--study_id", "S", "--ms_dir", str(tmp_path), "--outdir", str(tmp_path / "s")])
    with pytest.raises(LegacyLayerError, match="migrate"):
        main(["--study_id", "S", "--ms_dir", str(tmp_path), "--outdir", str(tmp_path / "s")])
    assert not (tmp_path / "s").exists()


def test_cli_ms_dir_exits_2(tmp_path):
    r = subprocess.run(
        [sys.executable, str(ROOT / "apps/api/scripts/ingest_study.py"), "--study_id", "S",
         "--ms_dir", str(tmp_path), "--outdir", str(tmp_path / "s")],
        capture_output=True, text=True, cwd=tmp_path,
    )
    assert r.returncode == 2
    assert r.stderr.startswith("error:") and "--protein-dir" in r.stderr


def test_wrong_layer_sidecar_rejected(tmp_path):
    d = _bundle_dir(tmp_path, "protein")
    with pytest.raises(ContractError, match="layer_id"):
        prepare_study_dir("S", tmp_path / "studies", phospho_dir=d)
    assert not (tmp_path / "studies" / "S").exists()


def test_no_layers_raises(tmp_path):
    with pytest.raises(ValueError, match="At least one"):
        prepare_study_dir("S", tmp_path / "studies")


def test_combined_prefixes_and_nan(tmp_path):
    kw = {f"{l}_dir": _bundle_dir(tmp_path, l) for l in LAYER_IDS}
    root = prepare_study_dir("S", tmp_path / "studies", **kw)
    c = pd.read_csv(root / "combined" / "logFC_matrix.csv", index_col="feature_id")
    assert list(c.index) == ["protein:P25963", "phospho:Q04206_S536", "rna:ENSG00000100906"]
    assert list(c.columns) == [f"{l}:logFC_{t}" for l in LAYER_IDS for t in ("T0", "T60")]
    assert pd.isna(c.loc["protein:P25963", "rna:logFC_T60"])
    assert pd.isna(c.loc["rna:ENSG00000100906", "phospho:logFC_T0"])
    assert c.loc["protein:P25963", "protein:logFC_T60"] == 1.0
    p = pd.read_csv(root / "combined" / "padj_matrix.csv", index_col="feature_id")
    assert pd.isna(p.loc["phospho:Q04206_S536", "protein:padj_T0"])


def test_same_accession_across_layers_stays_separate(tmp_path):
    pdir = _bundle_dir(tmp_path, "protein", ["P25963"])
    rdir = _bundle_dir(tmp_path, "rna", ["ENSG00000100906"])
    root = prepare_study_dir("S", tmp_path / "studies", protein_dir=pdir, rna_dir=rdir)
    c = pd.read_csv(root / "combined" / "logFC_matrix.csv", index_col="feature_id")
    assert len(c) == 2 and c.index.is_unique


def test_timepoints_not_resorted(tmp_path):
    d = _bundle_dir(tmp_path, "protein", tps=("T0", "T30", "T120"))
    root = prepare_study_dir("S", tmp_path / "studies", protein_dir=d)
    data = json.loads((root / "study.json").read_text())
    assert data["layers"]["protein"]["timepoints"] == ["T0", "T30", "T120"]
    assert data["layers"]["protein"]["path"] == "protein/layer.json"
    assert data["layers"]["protein"]["execution_mode"] == "synthetic"
    assert data["layers"]["protein"]["logFC_range"] == [0.0, 1.0]


def test_mixed_units_study_not_assessed(tmp_path):
    pdir = _bundle_dir(tmp_path, "protein", unit="minutes")
    rdir = _bundle_dir(tmp_path, "rna", tps=("T0", "T6h"), tvals=[0.0, 6.0], unit="hours")
    root = prepare_study_dir("S", tmp_path / "studies", protein_dir=pdir, rna_dir=rdir)
    data = json.loads((root / "study.json").read_text())
    assert data["integration"]["status"] == "not_assessed"
    assert data["layers"]["protein"]["time_unit"] == "minutes"
    assert data["layers"]["rna"]["time_unit"] == "hours"


def _digest(root):
    return {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(root.rglob("*")) if p.is_file()}


def test_existing_study_refused_and_untouched(tmp_path):
    d = _bundle_dir(tmp_path, "protein")
    root = prepare_study_dir("S", tmp_path / "studies", protein_dir=d)
    before = _digest(root)
    with pytest.raises(FileExistsError):
        prepare_study_dir("S", tmp_path / "studies", protein_dir=d)
    assert _digest(root) == before
    assert [p.name for p in (tmp_path / "studies").iterdir()] == ["S"]


def test_failure_leaves_no_partial_study(tmp_path):
    good = _bundle_dir(tmp_path, "protein")
    bad = tmp_path / "empty"
    bad.mkdir()
    with pytest.raises(FileNotFoundError):
        prepare_study_dir("S", tmp_path / "studies", protein_dir=good, rna_dir=bad)
    assert not (tmp_path / "studies").exists() or list((tmp_path / "studies").iterdir()) == []


def test_no_combined_flag(tmp_path):
    d = _bundle_dir(tmp_path, "protein")
    root = prepare_study_dir("S", tmp_path / "studies", protein_dir=d, combined=False)
    assert not (root / "combined").exists()
    assert json.loads((root / "study.json").read_text())["combined"] is None
    root2 = main(["--study_id", "S2", "--protein-dir", str(d), "--outdir", str(tmp_path / "studies"),
                  "--no-combined"])
    assert not (root2 / "combined").exists()


def test_cli_creates_study(tmp_path):
    root = main(["--study_id", "C", "--protein-dir", str(_bundle_dir(tmp_path, "protein")),
                 "--rna-dir", str(_bundle_dir(tmp_path, "rna")), "--outdir", str(tmp_path / "o")])
    assert (root / "study.json").is_file()


class TestMatrixValidation:
    def test_valid_logfc(self, tmp_path):
        d = _bundle_dir(tmp_path, "protein")
        df = validate_matrix(next(d.glob("*_logFC_matrix.csv")))
        assert df.index.name == "feature_id"

    def test_empty_matrix_raises(self, tmp_path):
        p = tmp_path / "empty_logFC_matrix.csv"
        pd.DataFrame(columns=["logFC_T0"]).to_csv(p, index_label="feature_id")
        with pytest.raises(ValueError, match="empty"):
            validate_matrix(p)

    def test_wrong_index_name_raises(self, tmp_path):
        p = tmp_path / "bad_logFC_matrix.csv"
        pd.DataFrame({"logFC_T0": [1.0]}, index=pd.Index(["P1"], name="protein")).to_csv(p)
        with pytest.raises(ValueError, match="feature_id"):
            validate_matrix(p)

    def test_bad_column_prefix_raises(self, tmp_path):
        p = tmp_path / "bad_logFC_matrix.csv"
        pd.DataFrame({"wrong_T0": [1.0]}, index=pd.Index(["P1"], name="feature_id")).to_csv(p)
        with pytest.raises(ValueError, match="Unexpected columns"):
            validate_matrix(p)

    def test_duplicate_features_raises(self, tmp_path):
        p = tmp_path / "dup_logFC_matrix.csv"
        pd.DataFrame({"logFC_T0": [1.0, 2.0]}, index=pd.Index(["P1", "P1"], name="feature_id")).to_csv(p)
        with pytest.raises(ValueError, match="Duplicate"):
            validate_matrix(p)

    def test_validate_matrix_rejects_padj_gt1(self, tmp_path):
        p = tmp_path / "x_padj_matrix.csv"
        pd.DataFrame({"padj_T0": [1.5]}, index=pd.Index(["P1"], name="feature_id")).to_csv(p)
        with pytest.raises(ValueError, match="padj"):
            validate_matrix(p)

    def test_validate_matrix_allows_nan_padj(self, tmp_path):
        p = tmp_path / "x_padj_matrix.csv"
        pd.DataFrame({"padj_T0": [np.nan, 0.5]}, index=pd.Index(["P1", "P2"], name="feature_id")).to_csv(p)
        assert len(validate_matrix(p)) == 2


def test_study_root_has_umask_default_mode(tmp_path):
    import os
    d = _bundle_dir(tmp_path, "protein")
    root = prepare_study_dir("S", tmp_path / "studies", protein_dir=d)
    umask = os.umask(0)
    os.umask(umask)
    assert (root.stat().st_mode & 0o777) == (0o777 & ~umask)


# ── final fix wave: B5 layer summary, B7 phospho rejected features ───


def test_layer_summary_records_organism_estimand_validation(tmp_path):
    kw = {f"{l}_dir": _bundle_dir(tmp_path, l) for l in LAYER_IDS}
    data = json.loads((prepare_study_dir("S", tmp_path / "studies", **kw) / "study.json").read_text())
    for l in LAYER_IDS:
        assert data["layers"][l]["organism"] == "Homo sapiens"
        assert data["layers"][l]["scientific_validation"] == "not_validated"
    assert data["layers"]["phospho"]["estimand"] == "site_abundance_unadjusted"
    assert data["layers"]["protein"]["estimand"] is None


def _rejected(d, name="phospho_rejected_features.tsv"):
    p = d / name
    p.write_text("source_site_id\tLabel\treason\nQ04206_K310\tT60_vs_T0\tnon-STY residue 'K'\n")
    return p


def test_phospho_rejected_features_copied(tmp_path):
    d = _bundle_dir(tmp_path, "phospho")
    src = _rejected(d)
    root = prepare_study_dir("S", tmp_path / "studies", phospho_dir=d)
    assert (root / "phospho" / "rejected_features.tsv").read_bytes() == src.read_bytes()


def test_phospho_without_rejected_file_ok(tmp_path):
    root = prepare_study_dir("S", tmp_path / "studies", phospho_dir=_bundle_dir(tmp_path, "phospho"))
    assert not (root / "phospho" / "rejected_features.tsv").exists()


def test_phospho_multiple_rejected_files_error(tmp_path):
    d = _bundle_dir(tmp_path, "phospho")
    _rejected(d)
    _rejected(d, "other_rejected_features.tsv")
    with pytest.raises(ValueError, match="rejected_features"):
        prepare_study_dir("S", tmp_path / "studies", phospho_dir=d)
    assert not (tmp_path / "studies" / "S").exists()


def test_cli_value_error_exits_2(tmp_path):
    r = subprocess.run([sys.executable, str(ROOT / "apps/api/scripts/ingest_study.py"),
                        "--study_id", "S", "--outdir", str(tmp_path / "s")],
                       capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode == 2 and r.stderr.startswith("error:") and "At least one" in r.stderr
