# references/

## Purpose

Versioned external reference resources: reference proteomes, genome FASTA
files, gene annotations, contaminant databases, and any other static inputs
that must be reproducible across runs.

## Layout

```
references/
├── human/
│   ├── UP000005640_9606_reviewed_20240101.fasta
│   ├── UP000005640_9606_reviewed_20240101.fasta.sha256
│   └── version.txt
├── contaminants/
│   ├── cRAP_20230117.fasta
│   └── version.txt
└── annotations/
    ├── Homo_sapiens.GRCh38.110.gtf.gz
    └── version.txt
```

## Rules

- Each reference directory contains a `version.txt` with the source URL,
  download date, and MD5/SHA-256 checksum.
- Reference files are read-only after download.
- Always use the exact filename (including version or date) in config files.
- Reference paths in provenance files must be absolute or project-relative.

## Adding a New Reference

```bash
wget -P references/human/ https://ftp.uniprot.org/pub/databases/uniprot/...
sha256sum references/human/UP000005640_9606_reviewed_20240101.fasta \
    > references/human/UP000005640_9606_reviewed_20240101.fasta.sha256
chmod 444 references/human/UP000005640_9606_reviewed_20240101.fasta
```
