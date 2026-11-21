"""RNA QC -> DESeq2-result ETL -> local ingestion contract test.

No FASTQ downloads, nf-core execution, R or containers are required.
"""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from rna_pipeline.validate_rnaseq_output import (
    _count_samples,
    validate_counts,
    validate_multiqc,
)


ROOT = Path(__file__).resolve().parents[1]
SAMPLESHEET = ROOT / "data/rna/samplesheet.csv"
IDMAP = ROOT / "data/idmap/ensembl_to_uniprot.tsv"


def run_command(args, *, env=None):
    result = subprocess.run(
        [str(arg) for arg in args],
        cwd=ROOT,
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert result.returncode == 0, (
        f"Command failed: {args}\n"
        f"STDOUT:\n{result.stdout}\n"
        f"STDERR:\n{result.stderr}"
    )


def test_rna_qc_etl_and_local_ingestion(tmp_path):
    # Reuse the four sample IDs from the repository.
    with SAMPLESHEET.open(newline="") as fh:
        sample_ids = [
            row["sample"] for row in csv.DictReader(fh)
        ]

    assert len(sample_ids) == 4
    assert len(set(sample_ids)) == 4
    assert _count_samples(SAMPLESHEET) == 4

    # Simulate nf-core/rnaseq MultiQC general statistics.
    multiqc = tmp_path / "multiqc_general_stats.txt"
    header = (
        "Sample\t"
        "STAR_mqc-generalstats-star-uniquely_mapped_percent\t"
        "RSeQC_mqc-generalstats-rseqc-rrna_pct\n"
    )
    multiqc.write_text(
        header +
        "".join(f"{s}\t85.0\t2.0\n" for s in sample_ids)
    )

    qc = validate_multiqc(multiqc)
    assert set(qc) == set(sample_ids)
    assert all(result["pass"] for result in qc.values())

    # Simulate Salmon's merged gene-count matrix.
    counts = tmp_path / "salmon.merged.gene_counts.tsv"
    with counts.open("w") as fh:
        fh.write("gene_id\t" + "\t".join(sample_ids) + "\n")
        for i in range(10_001):
            fh.write(f"ENSG{i:011d}\t100\t105\t120\t115\n")

    validate_counts(counts, n_samples=4)

    # Simulate the DESeq2 result contract consumed by our ETL.
    deseq_dir = tmp_path / "deseq2"
    deseq_dir.mkdir()

    synthetic = pd.DataFrame({
        "gene_id": [
            "ENSG00000100906",
            "ENSG00000109320",
            "ENSG_TEST_UNMAPPED",
        ],
        "log2FoldChange": [1.25, -0.75, 0.5],
        "padj": [0.01, 0.20, 0.05],
    })
    synthetic.to_csv(
        deseq_dir / "T6h_vs_T0.deseq2.results.tsv",
        sep="\t",
        index=False,
    )

    # Execute the real RNA ETL CLI.
    clean_dir = tmp_path / "clean"
    clean_dir.mkdir()
    prefix = clean_dir / "rna"

    run_command([
        sys.executable,
        ROOT / "etl/clean_to_timeseries.py",
        "--mode", "rna",
        "--input", deseq_dir,
        "--idmap", IDMAP,
        "--baseline", "T0",
        "--out_prefix", prefix,
        "--time-unit", "hours",
    ])

    layer = json.loads((clean_dir / "rna_layer.json").read_text())
    assert layer["time_unit"] == "hours"

    lfc_path = clean_dir / "rna_logFC_matrix.csv"
    padj_path = clean_dir / "rna_padj_matrix.csv"

    lfc = pd.read_csv(lfc_path, index_col="feature_id")
    padj = pd.read_csv(padj_path, index_col="feature_id")

    assert lfc.index.equals(padj.index)
    assert list(lfc.columns) == ["logFC_T0", "logFC_T6h"]
    assert list(padj.columns) == ["padj_T0", "padj_T6h"]
    assert len(lfc) == 3

    assert (lfc["logFC_T0"] == 0).all()
    assert (padj["padj_T0"] == 1).all()

    # Ensembl IDs stay primary; UniProt is crosswalk metadata only.
    assert lfc.loc["ENSG00000100906", "logFC_T6h"] == pytest.approx(1.25)
    assert lfc.loc["ENSG00000109320", "logFC_T6h"] == pytest.approx(-0.75)
    assert lfc.loc["ENSG_TEST_UNMAPPED", "logFC_T6h"] == pytest.approx(0.5)
    assert padj.loc["ENSG00000100906", "padj_T6h"] == pytest.approx(0.01)

    # Execute real local ingestion, with remote API disabled.
    env = os.environ.copy()
    env.pop("API_BASE_URL", None)
    env.pop("API_TOKEN", None)
    env["PYTHONPATH"] = str(ROOT)

    study_output = tmp_path / "studies"

    run_command([
        sys.executable,
        ROOT / "etl/db_write.py",
        "--lfc_matrix", lfc_path,
        "--padj_matrix", padj_path,
        "--study_id", "TEST_RNA001",
        "--layer", "rna",
        "--organism", "Homo sapiens",
        "--outdir", study_output,
    ], env=env)

    study_dir = study_output / "TEST_RNA001" / "rna"
    meta = json.loads((study_dir / "layer.json").read_text())
    assert not (study_dir / "meta.json").exists()

    assert meta["layer_id"] == "rna"
    assert meta["timepoints"] == ["T0", "T6h"]
    assert meta["execution_mode"] == "synthetic"

    pd.testing.assert_frame_equal(
        lfc,
        pd.read_csv(
            study_dir / "logFC_matrix.csv",
            index_col="feature_id",
        ),
    )
    pd.testing.assert_frame_equal(
        padj,
        pd.read_csv(
            study_dir / "padj_matrix.csv",
            index_col="feature_id",
        ),
    )
