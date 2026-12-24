"""The study-file schema, as data.

Each :class:`Field` names a TOML key (dotted, with ``<layer>`` standing for
``phospho``, ``protein`` or ``mrna``), its type, whether it is required, the
allowed values and a one-line help text. The loader validates against this
list, and the tests check that the template and ``docs/study-file.md`` cover
every field.
"""

from __future__ import annotations

from dataclasses import dataclass, field

SCHEMA_VERSION = 1

#: Pipeline releases ChronosForge was checked against (docs/checked.md).
PINNED_RELEASES: dict[str, str] = {
    "fetchngs": "2.0.0",
    "quantms": "1.10.0",
    "quantmsdiann": "v2.3.0",
    "rnaseq": "3.28.0",
}

#: GitHub repositories of the Nextflow pipelines.
PIPELINE_REPOS: dict[str, str] = {
    "fetchngs": "nf-core/fetchngs",
    "quantms": "bigbio/quantms",
    "quantmsdiann": "bigbio/quantmsdiann",
    "rnaseq": "nf-core/rnaseq",
}

#: Tag commits read on 2026-12-24 (docs/checked.md).
PINNED_COMMITS: dict[str, str] = {
    "fetchngs": "a41a9e370a3731188c713ac1a374ea10084f2491",
    "quantms": "6a721f07e35d5a7892aea23d93914e125de1392a",
    "quantmsdiann": "b920876b7f6c68273f4fc9db0f1db4ceda5d3e51",
    "rnaseq": "f24c6c0e9469d04975d87c3a8bf9020800978782",
}

#: Pipelines that define no conda or mamba profile in their release
#: (docs/checked.md): they need a container engine.
CONTAINER_ONLY = frozenset({"quantms", "quantmsdiann"})

LAYERS = ("phospho", "protein", "mrna")
MS_LAYERS = ("phospho", "protein")
MS_ENGINES = ("fragpipe", "maxquant", "quantms", "quantmsdiann")
STATUSES = ("pending", "approved", "rejected")
CONTAINER_PROFILES = ("docker", "singularity", "apptainer", "podman", "charliecloud", "shifter")
CONDA_PROFILES = ("conda", "mamba")


@dataclass(frozen=True)
class Field:
    """One key of the study file."""

    key: str
    type: type | tuple[type, ...]
    required: bool
    help: str
    allowed: tuple[object, ...] = field(default=())


FIELDS: tuple[Field, ...] = (
    Field("schema_version", int, True, "Version of this schema.", (SCHEMA_VERSION,)),
    Field("id", str, True, "Study id; must equal the file name without .toml."),
    Field("title", str, True, "Short title of the study."),
    Field("status", str, True, "Curation status.", STATUSES),
    Field("rejection_reason", str, False, "Why the study was rejected (required if rejected)."),
    Field("curated_by", str, False, "Who curated the study file."),
    Field("organism.name", str, True, "Scientific name, as in the dataset's record."),
    Field("organism.taxon", int, True, "NCBI taxon id."),
    Field("accessions.pride", list, False, "PRIDE / ProteomeXchange ids (PXD...)."),
    Field("accessions.geo", list, False, "GEO series (GSE...)."),
    Field("accessions.sra", list, False, "SRA / ENA run or project ids."),
    Field("accessions.doi", list, False, "Publications describing the data."),
    Field("references.protein_fasta", str, False, "Protein FASTA for MS searches."),
    Field("references.genome_fasta", str, False, "Genome FASTA for nf-core/rnaseq."),
    Field("references.annotation_gtf", str, False, "Gene annotation (GTF) for nf-core/rnaseq."),
    Field("run.profile", str, True, "Nextflow profile(s), e.g. 'mamba' or 'apptainer'."),
    Field("run.work", str, True, "Nextflow work folder."),
    Field("run.outdir", str, True, "Folder for every output of this study."),
    Field("run.conda_cache", str, False, "NXF_CONDA_CACHEDIR (default: the pixi one)."),
    Field("run.nextflow_config", list, False, "Extra -c config files (institutional)."),
    Field("run.profiles", dict, False, "Profile per pipeline, e.g. {quantms = 'apptainer'}."),
    Field("pipelines.fetchngs", str, False, "nf-core/fetchngs release.", ("2.0.0",)),
    Field("pipelines.quantms", str, False, "bigbio/quantms release.", ("1.10.0",)),
    Field("pipelines.quantmsdiann", str, False, "bigbio/quantmsdiann release.", ("v2.3.0",)),
    Field("pipelines.rnaseq", str, False, "nf-core/rnaseq release.", ("3.28.0",)),
    Field("fragpipe.executable", str, False, "Path to fragpipe/bin/fragpipe (you install it)."),
    Field("fragpipe.version", str, False, "FragPipe version you installed, e.g. '25.0'."),
    Field("fragpipe.workflow_phospho", str, False, "Workflow file for phospho, e.g. LFQ-phospho."),
    Field("fragpipe.workflow_protein", str, False, "Workflow file for protein, e.g. LFQ-MBR."),
    Field("fragpipe.threads", int, False, "--threads (0: FragPipe chooses)."),
    Field("fragpipe.ram", int, False, "--ram in GB (0: FragPipe chooses)."),
    Field(
        "maxquant.dir", str, False, "MaxQuant folder holding bin/MaxQuantCmd.dll (you install it)."
    ),
    Field("maxquant.version", str, False, "MaxQuant version you installed, e.g. '2.9.0.0'."),
    Field("maxquant.threads", int, False, "numThreads in mqpar.xml (0: MaxQuant's default)."),
    Field("params.fetchngs", dict, False, "Extra fetchngs parameters (name = value)."),
    Field("params.quantms", dict, False, "Extra quantms parameters."),
    Field("params.quantmsdiann", dict, False, "Extra quantmsdiann parameters."),
    Field("params.rnaseq", dict, False, "Extra rnaseq parameters."),
    Field("params.fragpipe", dict, False, "Workflow overrides (key = value) for FragPipe."),
    Field("params.maxquant", dict, False, "mqpar.xml overrides (element = value) for MaxQuant."),
    Field("release.root", str, False, "Folder named 'results' that releases go under."),
    Field("release.ledger_dir", str, False, "External digest ledger (outside release.root)."),
    Field("release.project", str, False, "Project id, e.g. 'TRK_NB' (A-Z, 0-9, _; 3-32)."),
    Field("release.dataset", str, False, "Dataset id, e.g. 'PXD054441'."),
    Field("release.analysis", str, False, "Analysis id, e.g. 'SHSY5Y_NTRK1'."),
    Field("release.version", str, False, "Release version vX.Y.Z; never reused."),
    Field("layers.<layer>.design", str, True, "SDRF (MS) or sample sheet (mRNA)."),
    Field("layers.<layer>.time_unit", str, True, "Unit of bare times: s, min or h (d -> h)."),
    Field(
        "layers.<layer>.engine", str, True, "fragpipe, maxquant, quantms, quantmsdiann or rnaseq."
    ),
    Field("layers.<layer>.raw_dir", str, True, "Where the raw files are, or will be downloaded."),
    Field("layers.<layer>.acquisition", str, False, "MS only: DDA or DIA.", ("DDA", "DIA")),
    Field("layers.<layer>.label", str, False, "MS only: 'label free', 'TMT', ... as in the SDRF."),
    Field(
        "layers.<layer>.enrichment",
        str,
        False,
        "MS only: phospho or none.",
        ("phospho", "none"),
    ),
    Field(
        "layers.<layer>.condition_columns",
        list,
        False,
        "MS only: SDRF columns of the condition.",
    ),
    Field("layers.<layer>.time_column", str, False, "MS only: SDRF column holding the time."),
    Field(
        "layers.<layer>.replicate_column",
        str,
        False,
        "MS only: SDRF column of the biological replicate.",
    ),
    Field(
        "layers.<layer>.tech_replicate_column",
        str,
        False,
        "MS only: SDRF column of the technical replicate.",
    ),
    Field("layers.<layer>.exclude", dict, False, "Runs to leave out: {sample = 'reason'}."),
    Field("adopt.<layer>.file", str, True, "Where the adopted table is (or will be) on disk."),
    Field("adopt.<layer>.source", str, True, "Where it came from, in words."),
    Field("adopt.<layer>.url", str, False, "Download URL of the table."),
    Field("adopt.<layer>.tool", str, True, "Tool that produced it, e.g. FragPipe."),
    Field("adopt.<layer>.tool_version", str, True, "Its version, or 'unknown' and why."),
    Field("adopt.<layer>.design", str, True, "ptmcurve design file for its samples."),
    Field("adopt.<layer>.sha256", str, False, "Expected SHA-256, if known."),
)

FIELD_KEYS = frozenset(f.key for f in FIELDS)

#: Default SDRF columns (the SDRF specification's names).
SDRF_DATA_FILE = "comment[data file]"
SDRF_SOURCE = "source name"
SDRF_ENRICHMENT = "characteristics[enrichment process]"
SDRF_REPLICATE = "characteristics[biological replicate]"
SDRF_TECH_REPLICATE = "comment[technical replicate]"
SDRF_ACQUISITION = "comment[proteomics data acquisition method]"
SDRF_LABEL = "comment[label]"

#: SDRF enrichment values (compared case-insensitively) and what they mean
#: here. Both appear in bigbio/proteomics-sample-metadata @ f499c68; any other
#: value is an error, never a guess.
ENRICHMENT_VALUES: dict[str, str] = {
    "enrichment of phosphorylated protein": "phospho",
    "no enrichment": "none",
}
