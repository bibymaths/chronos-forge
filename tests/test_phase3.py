#!/usr/bin/env python3
"""Phase 3 tests — validate rna_pipeline scripts and validation logic.

The validation-logic tests use synthetic fixtures so they always run,
regardless of whether nf-core/rnaseq has been executed.
"""

import csv
import json
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
RNA_PIPELINE = ROOT / "rna_pipeline"


# ── 3A  run_rnaseq.sh ──────────────────────────────────────────────


def test_run_rnaseq_script_exists():
    """run_rnaseq.sh must exist and be executable."""
    script = RNA_PIPELINE / "run_rnaseq.sh"
    assert script.exists(), "rna_pipeline/run_rnaseq.sh not found"
    assert script.stat().st_mode & 0o111, "run_rnaseq.sh is not executable"


def test_run_rnaseq_script_contents():
    """run_rnaseq.sh must invoke nf-core/rnaseq with expected parameters."""
    text = (RNA_PIPELINE / "run_rnaseq.sh").read_text()
    assert "nf-core/rnaseq" in text
    assert "-r 3.14.0" in text
    assert "--aligner star_salmon" in text
    assert 'GENOME="GRCh38"' in text
    assert 'results/rna/rnaseq"' in text
    assert "--genome" in text
    assert "--outdir" in text
    assert "-resume" in text


# ── 3B  validate_rnaseq_output.py ──────────────────────────────────


def test_validate_script_exists():
    """validate_rnaseq_output.py must exist."""
    script = RNA_PIPELINE / "validate_rnaseq_output.py"
    assert script.exists(), "rna_pipeline/validate_rnaseq_output.py not found"


def test_validate_script_importable():
    """The validation module should be importable without side effects."""
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "validate_rnaseq_output",
        RNA_PIPELINE / "validate_rnaseq_output.py",
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert hasattr(mod, "validate_multiqc")
    assert hasattr(mod, "validate_counts")
    assert hasattr(mod, "main")


# -- fixtures for synthetic data --


@pytest.fixture()
def fake_multiqc(tmp_path):
    """Write a minimal MultiQC general-stats TSV."""
    stats = tmp_path / "multiqc_general_stats.txt"
    stats.write_text(textwrap.dedent("""\
        Sample\tSTAR_mqc-generalstats-star-uniquely_mapped_percent\tRSeQC_mqc-generalstats-rseqc-rrna_pct
        T0_rep1\t85.3\t2.1
        T0_rep2\t82.0\t3.4
        T6h_rep1\t78.5\t1.9
        T6h_rep2\t80.1\t2.8
    """))
    return stats


@pytest.fixture()
def fake_multiqc_fail(tmp_path):
    """Write a MultiQC TSV where one sample has low mapping rate."""
    stats = tmp_path / "multiqc_general_stats.txt"
    stats.write_text(textwrap.dedent("""\
        Sample\tSTAR_mqc-generalstats-star-uniquely_mapped_percent\tRSeQC_mqc-generalstats-rseqc-rrna_pct
        T0_rep1\t85.3\t2.1
        T0_rep2\t55.0\t3.4
        T6h_rep1\t78.5\t1.9
        T6h_rep2\t80.1\t15.0
    """))
    return stats


@pytest.fixture()
def fake_counts(tmp_path):
    """Write a minimal gene-count matrix with >10 000 rows and 5 columns."""
    counts = tmp_path / "salmon.merged.gene_counts.tsv"
    n_genes = 10_500  # must exceed MIN_GENE_COUNT (10 000) in validation
    header = "gene_id\tT0_rep1\tT0_rep2\tT6h_rep1\tT6h_rep2\n"
    rows = "".join(f"ENSG{i:011d}\t{i}\t{i+1}\t{i+2}\t{i+3}\n" for i in range(n_genes))
    counts.write_text(header + rows)
    return counts


@pytest.fixture()
def fake_multiqc_missing_rrna_col(tmp_path):
    """Write a MultiQC TSV that is missing the rRNA column."""
    stats = tmp_path / "multiqc_general_stats.txt"
    stats.write_text(textwrap.dedent("""\
        Sample\tSTAR_mqc-generalstats-star-uniquely_mapped_percent
        T0_rep1\t85.3
        T0_rep2\t82.0
    """))
    return stats


@pytest.fixture()
def fake_counts_exact_threshold(tmp_path):
    """Gene-count matrix with exactly MIN_GENE_COUNT (10 000) genes — should fail."""
    counts = tmp_path / "salmon.merged.gene_counts.tsv"
    header = "gene_id\tT0_rep1\tT0_rep2\tT6h_rep1\tT6h_rep2\n"
    rows = "".join(f"ENSG{i:011d}\t{i}\t{i+1}\t{i+2}\t{i+3}\n" for i in range(10_000))
    counts.write_text(header + rows)
    return counts


@pytest.fixture()
def fake_samplesheet_with_lanes(tmp_path):
    """Samplesheet where the same sample has two rows (e.g. two lanes)."""
    ss = tmp_path / "samplesheet.csv"
    ss.write_text(textwrap.dedent("""\
        sample,fastq_1,fastq_2,strandedness
        T0_rep1,T0_rep1_L001_R1.fastq.gz,T0_rep1_L001_R2.fastq.gz,auto
        T0_rep1,T0_rep1_L002_R1.fastq.gz,T0_rep1_L002_R2.fastq.gz,auto
        T6h_rep1,T6h_rep1_R1.fastq.gz,T6h_rep1_R2.fastq.gz,auto
    """))
    return ss


@pytest.fixture()
def fake_counts_too_few_genes(tmp_path):
    """Gene-count matrix with only 50 genes."""
    counts = tmp_path / "salmon.merged.gene_counts.tsv"
    header = "gene_id\tT0_rep1\tT0_rep2\tT6h_rep1\tT6h_rep2\n"
    rows = "".join(f"ENSG{i:011d}\t{i}\t{i+1}\t{i+2}\t{i+3}\n" for i in range(50))
    counts.write_text(header + rows)
    return counts


def _load_validate_module():
    """Dynamically import validate_rnaseq_output.py."""
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "validate_rnaseq_output",
        RNA_PIPELINE / "validate_rnaseq_output.py",
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_validate_multiqc_pass(fake_multiqc):
    """All four synthetic samples should pass QC."""
    mod = _load_validate_module()
    results = mod.validate_multiqc(fake_multiqc)
    assert len(results) == 4
    for sample, info in results.items():
        assert info["pass"] is True, f"{sample} unexpectedly failed"
        assert info["mapping_rate"] > 70.0


def test_validate_multiqc_fail(fake_multiqc_fail):
    """Samples with low mapping or high rRNA must be flagged."""
    mod = _load_validate_module()
    results = mod.validate_multiqc(fake_multiqc_fail)

    assert results["T0_rep2"]["pass"] is False, "low mapping rate should fail"
    assert results["T6h_rep2"]["pass"] is False, "high rRNA should fail"
    assert results["T0_rep1"]["pass"] is True


def test_validate_counts_pass(fake_counts):
    """Gene-count matrix with correct dimensions should pass."""
    mod = _load_validate_module()
    # 4 samples → 5 columns (gene_id + 4)
    mod.validate_counts(fake_counts, n_samples=4)


def test_validate_counts_too_few_genes(fake_counts_too_few_genes):
    """Gene-count matrix with <10 000 genes must cause SystemExit."""
    mod = _load_validate_module()
    with pytest.raises(SystemExit):
        mod.validate_counts(fake_counts_too_few_genes, n_samples=4)


def test_validate_counts_wrong_columns(fake_counts):
    """Wrong sample count must cause SystemExit."""
    mod = _load_validate_module()
    with pytest.raises(SystemExit):
        # fixture has 5 columns (gene_id + 4 samples); n_samples=5 expects 6
        mod.validate_counts(fake_counts, n_samples=5)


def test_validate_multiqc_missing_column_exits(fake_multiqc_missing_rrna_col):
    """Missing rRNA column in MultiQC stats must cause SystemExit."""
    mod = _load_validate_module()
    with pytest.raises(SystemExit):
        mod.validate_multiqc(fake_multiqc_missing_rrna_col)


def test_validate_counts_exact_threshold_fails(fake_counts_exact_threshold):
    """Gene-count matrix with exactly MIN_GENE_COUNT genes must fail (need >)."""
    mod = _load_validate_module()
    with pytest.raises(SystemExit):
        mod.validate_counts(fake_counts_exact_threshold, n_samples=4)


def test_count_samples_unique(fake_samplesheet_with_lanes):
    """_count_samples() must count unique sample IDs, not total rows."""
    mod = _load_validate_module()
    count = mod._count_samples(fake_samplesheet_with_lanes)
    assert count == 2, "Two unique samples expected even with duplicate rows"


# ── 3C  run_diffabundance.sh ───────────────────────────────────────


def test_run_diffabundance_script_exists():
    """run_diffabundance.sh must exist and be executable."""
    script = RNA_PIPELINE / "run_diffabundance.sh"
    assert script.exists(), "rna_pipeline/run_diffabundance.sh not found"
    assert script.stat().st_mode & 0o111, "run_diffabundance.sh is not executable"


def test_run_diffabundance_script_contents():
    """run_diffabundance.sh must invoke nf-core/differentialabundance."""
    text = (RNA_PIPELINE / "run_diffabundance.sh").read_text()
    assert "nf-core/differentialabundance" in text
    assert "-r 1.4.0" in text
    assert "--deseq2_vst true" in text
    assert "--study_type rnaseq" in text
    assert "data/rna/contrasts.csv" in text
    assert "--contrasts" in text
    assert "-resume" in text
