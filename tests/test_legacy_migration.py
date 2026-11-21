"""Read-only v1 reader and protein-only v1 -> v2 converter."""

import dataclasses
import hashlib
import json
import subprocess
import sys

import pandas as pd
import pytest

from apps.api.contracts.layers import ContractError, LayerMeta
from apps.api.contracts.legacy import migrate_v1_to_v2, read_v1_study
from apps.api.contracts.validate import validate_layer_meta

ENS = ["ENSG00000000001", "ENSG00000000002"]
UNIP = ["P12345", "Q9UHD8"]


def _write_matrices(d, ids, tps):
    d.mkdir(parents=True)
    lfc = pd.DataFrame({f"logFC_{t}": ([0.0] * len(ids) if t == "T0" else [1.5, float("nan")][: len(ids)])
                        for t in tps}, index=pd.Index(ids, name="feature_id"))
    padj = pd.DataFrame({f"padj_{t}": ([1.0] * len(ids) if t == "T0" else [0.01, float("nan")][: len(ids)])
                         for t in tps}, index=pd.Index(ids, name="feature_id"))
    lfc.to_csv(d / "logFC_matrix.csv")
    padj.to_csv(d / "padj_matrix.csv")


def make_v1(tmp_path, rna_ids=ENS, name="v1root", with_ms=True):
    root = tmp_path / name / "oldstudy"
    layers = {}
    if with_ms:
        _write_matrices(root / "ms", ["P1", "P2;P3"], ["T0", "T120", "T30"])
        layers["ms"] = {"features": 2, "timepoints": ["T0", "T120", "T30"], "logFC_range": [0, 1.5]}
    _write_matrices(root / "rna", rna_ids, ["T0", "T6h"])
    layers["rna"] = {"features": 2, "timepoints": ["T0", "T6h"], "logFC_range": [0, 1.5]}
    _write_matrices(root / "combined", ["ms::P1", "rna::" + rna_ids[0]], ["T0"])
    (root / "study.json").write_text(json.dumps(
        {"study_id": "oldstudy", "created": "2024-01-01T00:00:00", "layers": layers,
         "combined": {"features": 4}}))
    return root


def digests(root):
    return {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(root.rglob("*")) if p.is_file()}


def test_read_v1(tmp_path):
    s = read_v1_study(make_v1(tmp_path))
    assert set(s.layers) == {"ms", "rna"}
    lfc, padj = s.layers["ms"]
    assert list(lfc.index) == ["P1", "P2;P3"] and all(isinstance(i, str) for i in lfc.index)
    assert lfc["logFC_T30"].isna().sum() == 1  # NaN preserved
    assert s.manifest["study_id"] == "oldstudy"


def test_read_rejects_v2(tmp_path):
    root = make_v1(tmp_path)
    m = json.loads((root / "study.json").read_text())
    m["schema_version"] = "2.0"
    (root / "study.json").write_text(json.dumps(m))
    with pytest.raises(ContractError, match="not a v1 study"):
        read_v1_study(root)


def test_read_rejects_unknown_layer_and_missing_dir(tmp_path):
    root = make_v1(tmp_path)
    m = json.loads((root / "study.json").read_text())
    m["layers"]["phospho"] = {}
    (root / "study.json").write_text(json.dumps(m))
    with pytest.raises(ContractError, match="not a v1 study"):
        read_v1_study(root)
    with pytest.raises(ContractError, match="not a v1 study"):
        read_v1_study(tmp_path / "nonexistent")


def test_ms_requires_assertion(tmp_path):
    with pytest.raises(ContractError, match="assert_protein_level"):
        migrate_v1_to_v2(make_v1(tmp_path), tmp_path / "out", assert_protein_level=False,
                         provenance_note="n", organism="Homo sapiens")
    assert not (tmp_path / "out").exists()


def _migrate(tmp_path, root=None, **kw):
    root = root or make_v1(tmp_path)
    kw.setdefault("organism", "Homo sapiens")
    return root, migrate_v1_to_v2(root, tmp_path / "out", assert_protein_level=True,
                                  provenance_note="asserted by curator", **kw)


def test_converts_ms_to_protein_never_phospho(tmp_path):
    _, out = _migrate(tmp_path)
    m = json.loads((out / "study.json").read_text())
    assert m["schema_version"] == "2.0" and m["study_id"] == "oldstudy"
    assert set(m["layers"]) == {"protein", "rna"}
    assert not (out / "phospho").exists()
    lfc = pd.read_csv(out / "protein" / "logFC_matrix.csv", index_col=0, dtype={"feature_id": str})
    assert list(lfc.columns) == ["logFC_T0", "logFC_T30", "logFC_T120"]  # numeric order
    assert lfc["logFC_T30"].isna().sum() == 1
    md = pd.read_csv(out / "protein" / "feature_metadata.tsv", sep="\t", index_col=0, dtype=str,
                     keep_default_na=False)
    assert md.loc["P2;P3", "mapping_status"] == "protein_group"
    assert md.loc["P1", "provenance"] == "legacy_v1:ms/logFC_matrix.csv"
    rmd = pd.read_csv(out / "rna" / "feature_metadata.tsv", sep="\t", index_col=0, dtype=str,
                      keep_default_na=False)
    assert set(rmd["crosswalk_status"]) == {"none"} and set(rmd["mapping_status"]) == {"primary_id"}
    meta = json.loads((out / "rna" / "layer.json").read_text())
    assert meta["lfc_shrinkage"] == "unknown" and meta["time_unit"] == "hours"
    assert meta["source_contrast_labels"] == {"T0": None, "T6h": None}
    pm = json.loads((out / "protein" / "layer.json").read_text())
    assert pm["time_unit"] == "unknown"


def test_v1_untouched(tmp_path):
    root = make_v1(tmp_path)
    before = digests(root)
    _migrate(tmp_path, root)
    assert digests(root) == before


def test_derived_from_digests_recorded(tmp_path):
    root, out = _migrate(tmp_path)
    for layer, v1 in (("protein", "ms"), ("rna", "rna")):
        meta = json.loads((out / layer / "layer.json").read_text())
        assert meta["statistical_method"] == "LEGACY_V1_UNRECORDED"
        assert meta["source_dataset"] == "LEGACY_V1:oldstudy"
        assert meta["execution_mode"] == "synthetic" and meta["scientific_validation"] == "not_validated"
        prov = meta["provenance"]
        assert prov["generator"] == "legacy.migrate_v1_to_v2" and prov["note"] == "asserted by curator"
        df = prov["derived_from"]
        assert df["schema_version"] == "1" and df["path"] == str(root.resolve())  # B8
        assert df["files"][f"{v1}/logFC_matrix.csv"] == hashlib.sha256(
            (root / v1 / "logFC_matrix.csv").read_bytes()).hexdigest()
        assert f"{v1}/padj_matrix.csv" in df["files"] and "study.json" in df["files"]


def test_uniprot_rna_rejected(tmp_path):
    root = make_v1(tmp_path, rna_ids=UNIP)
    with pytest.raises(ContractError, match="UniProt-keyed v1 RNA cannot be converted"):
        migrate_v1_to_v2(root, tmp_path / "out", assert_protein_level=True, provenance_note="n",
                         organism="Homo sapiens")
    assert not (tmp_path / "out").exists()


def test_dest_exists_refused(tmp_path):
    root, out = _migrate(tmp_path)
    with pytest.raises(FileExistsError):
        migrate_v1_to_v2(root, tmp_path / "out", assert_protein_level=True, provenance_note="n",
                         organism="Homo sapiens")


def test_dest_inside_src_refused(tmp_path):
    root = make_v1(tmp_path)
    before = digests(root)
    for dest in (root, root / "sub"):
        with pytest.raises(ValueError, match="inside"):
            migrate_v1_to_v2(root, dest, assert_protein_level=True, provenance_note="n",
                             organism="Homo sapiens")
    assert digests(root) == before and not (root / "sub").exists()


def test_baseline_ambiguity_rejected(tmp_path):
    root = make_v1(tmp_path)
    p = root / "ms" / "logFC_matrix.csv"
    df = pd.read_csv(p, index_col=0)
    df["logFC_T30"] = 0.0
    df.to_csv(p)
    q = root / "ms" / "padj_matrix.csv"
    d2 = pd.read_csv(q, index_col=0)
    d2["padj_T30"] = 1.0
    d2.to_csv(q)
    with pytest.raises(ContractError, match="baseline"):
        migrate_v1_to_v2(root, tmp_path / "out", assert_protein_level=True, provenance_note="n",
                         organism="Homo sapiens")


def test_rna_only_needs_no_assertion(tmp_path):
    root = make_v1(tmp_path, with_ms=False)
    out = migrate_v1_to_v2(root, tmp_path / "out", assert_protein_level=False, provenance_note="n",
                           organism="Homo sapiens")
    assert {p.name for p in out.iterdir() if p.is_dir()} == {"rna", "combined"}


def test_converted_is_synthetic_and_cannot_pass_real(tmp_path):
    _, out = _migrate(tmp_path)
    for layer in ("protein", "rna"):
        meta = LayerMeta.from_dict(json.loads((out / layer / "layer.json").read_text()))
        assert validate_layer_meta(meta) == []
        flipped = dataclasses.replace(meta, execution_mode="real")
        assert validate_layer_meta(flipped)


def test_cli(tmp_path):
    root = make_v1(tmp_path)
    cmd = [sys.executable, "-m", "apps.api.contracts.legacy", "--src", str(root),
           "--outdir", str(tmp_path / "out"), "--note", "x", "--organism", "Homo sapiens"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    assert r.returncode == 2 and "assert_protein_level" in r.stderr and r.stderr.startswith("error:")
    r = subprocess.run(cmd + ["--assert-protein-level"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "out" / "oldstudy" / "study.json").exists()


# ── final fix wave: B8 organism required, resolved derived_from.path ──


def test_organism_required(tmp_path):
    root = make_v1(tmp_path)
    with pytest.raises(TypeError, match="organism"):
        migrate_v1_to_v2(root, tmp_path / "out", assert_protein_level=True, provenance_note="n")
    with pytest.raises(ValueError, match="organism"):
        migrate_v1_to_v2(root, tmp_path / "out", assert_protein_level=True, provenance_note="n",
                         organism=" ")
    r = subprocess.run([sys.executable, "-m", "apps.api.contracts.legacy", "--src", str(root),
                        "--outdir", str(tmp_path / "out"), "--note", "x", "--assert-protein-level"],
                       capture_output=True, text=True)
    assert r.returncode == 2 and "--organism" in r.stderr
    assert not (tmp_path / "out").exists()


def test_derived_from_path_is_resolved_absolute(tmp_path, monkeypatch):
    make_v1(tmp_path)
    monkeypatch.chdir(tmp_path)
    out = migrate_v1_to_v2("v1root/oldstudy", tmp_path / "out", assert_protein_level=True,
                           provenance_note="n", organism="Mus musculus")
    meta = json.loads((out / "protein" / "layer.json").read_text())
    assert meta["provenance"]["derived_from"]["path"] == str((tmp_path / "v1root/oldstudy").resolve())
    assert meta["organism"] == "Mus musculus"
