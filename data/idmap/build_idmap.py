#!/usr/bin/env python3
"""Legacy, unverified: query the UniProt id-mapping API for a hand-typed gene list.

The Ensembl gene ids below were typed by hand. They were described as the
MSigDB HALLMARK_TNFA_SIGNALING_VIA_NFKB gene set; it was never compared with
any MSigDB release, and it contains duplicates. The
committed ``*.tsv`` files did not come from this script unedited (they paired
NFKB2 with Q04864, which is REL); see ``data/idmap/README.md``.

ChronosForge no longer maps identifiers. This script is kept only for the
legacy ETL and is removed with it.
"""

import csv
import json
import os
import sys
import time
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

DATA_DIR = Path(__file__).resolve().parent

UNIPROT_API = "https://rest.uniprot.org"

# Hand-typed Ensembl gene ids (unverified; see the module docstring)
TNF_SIGNALING_ENSEMBL_IDS = [
    "ENSG00000100906",  # NFKBIA
    "ENSG00000077150",  # NFKB2
    "ENSG00000109320",  # NFKBIE
    "ENSG00000023445",  # BIRC3
    "ENSG00000141682",  # PMAIP1
    "ENSG00000162924",  # REL
    "ENSG00000115008",  # IL1A
    "ENSG00000125538",  # IL1B
    "ENSG00000136244",  # IL6
    "ENSG00000169429",  # CXCL8
    "ENSG00000108691",  # CCL2
    "ENSG00000081041",  # CXCL2
    "ENSG00000163739",  # CXCL1
    "ENSG00000163734",  # CXCL3
    "ENSG00000169245",  # CXCL10
    "ENSG00000162711",  # NLRP3
    "ENSG00000073756",  # PTGS2
    "ENSG00000112715",  # VEGFA
    "ENSG00000170345",  # FOS
    "ENSG00000177606",  # JUN
    "ENSG00000175592",  # FOSL1
    "ENSG00000069667",  # RORA
    "ENSG00000123358",  # NR4A1
    "ENSG00000153234",  # NR4A2
    "ENSG00000119508",  # NR4A3
    "ENSG00000087074",  # PPP1R15A
    "ENSG00000128016",  # ZFP36
    "ENSG00000100311",  # PDGFB
    "ENSG00000185022",  # MAFF
    "ENSG00000116016",  # EPAS1
    "ENSG00000186350",  # RXRA
    "ENSG00000105329",  # TGFB1
    "ENSG00000130513",  # GDF15
    "ENSG00000134321",  # RSAD2
    "ENSG00000134107",  # BHLHE40
    "ENSG00000100906",  # NFKBIA (dup — filtered later)
    "ENSG00000115604",  # IL18
    "ENSG00000136634",  # IL10
    "ENSG00000120217",  # CD274
    "ENSG00000135046",  # ANXA1
    "ENSG00000115415",  # STAT1
    "ENSG00000170581",  # STAT2
    "ENSG00000168610",  # STAT3
    "ENSG00000138795",  # LEF1
    "ENSG00000100320",  # RBPJ
    "ENSG00000067560",  # RHOA
    "ENSG00000116062",  # MSH6
    "ENSG00000091831",  # ESR1
    "ENSG00000100994",  # PYGB
    "ENSG00000197081",  # IGF2R
    "ENSG00000102882",  # MAPK3
    "ENSG00000100030",  # MAPK1
    "ENSG00000169032",  # MAP2K1
    "ENSG00000126934",  # MAP2K2
    "ENSG00000109339",  # MAPK10
    "ENSG00000107643",  # MAPK8
    "ENSG00000050748",  # MAPK9
    "ENSG00000185386",  # MAPK11
    "ENSG00000112062",  # MAPK14
    "ENSG00000156711",  # MAPK13
    "ENSG00000188130",  # MAPK12
    "ENSG00000104312",  # RIPK2
    "ENSG00000163453",  # IGFBP7
    "ENSG00000137265",  # IRF4
    "ENSG00000185507",  # IRF7
    "ENSG00000140968",  # IRF8
    "ENSG00000162772",  # ATF3
    "ENSG00000141510",  # TP53
    "ENSG00000087088",  # BAX
    "ENSG00000171552",  # BCL2L1
    "ENSG00000149311",  # ATM
    "ENSG00000163932",  # PRKCD
    "ENSG00000168461",  # RAB31
    "ENSG00000197461",  # PDGFA
    "ENSG00000078900",  # TP73
    "ENSG00000196549",  # MME
    "ENSG00000137338",  # PDCD1LG2
    "ENSG00000107104",  # KPNB1
    "ENSG00000120738",  # EGR1
    "ENSG00000122877",  # EGR2
    "ENSG00000179388",  # EGR3
    "ENSG00000089250",  # NOS3
    "ENSG00000165949",  # IFI27
    "ENSG00000111537",  # IFNG
    "ENSG00000186803",  # IFNA1
    "ENSG00000125347",  # IRF1
    "ENSG00000168610",  # STAT3 (dup)
    "ENSG00000126353",  # CCR7
    "ENSG00000006468",  # ETV1
    "ENSG00000090104",  # RGS1
    "ENSG00000142208",  # AKT1
    "ENSG00000105221",  # AKT2
    "ENSG00000117020",  # AKT3
    "ENSG00000105851",  # PIK3CG
    "ENSG00000145675",  # PIK3R1
    "ENSG00000171862",  # PTEN
    "ENSG00000078549",  # ADCY7
    "ENSG00000162367",  # TAL1
    "ENSG00000120217",  # CD274 (dup)
    "ENSG00000110324",  # IL10RA
    "ENSG00000134460",  # IL2RA
    "ENSG00000162654",  # GBP4
    "ENSG00000154451",  # GBP5
    "ENSG00000117228",  # GBP1
    "ENSG00000162645",  # GBP2
    "ENSG00000100867",  # DHRS2
    "ENSG00000169860",  # P2RX7
    "ENSG00000120129",  # DUSP1
    "ENSG00000158050",  # DUSP2
    "ENSG00000162585",  # FAAP20
    "ENSG00000164330",  # EBF1
    "ENSG00000184557",  # SOCS3
    "ENSG00000111679",  # PTPN6
    "ENSG00000179295",  # PTPN11
    "ENSG00000149269",  # PAK1
    "ENSG00000168090",  # COPS6
    "ENSG00000121594",  # CD80
    "ENSG00000114013",  # CD86
    "ENSG00000169442",  # CD52
    "ENSG00000117091",  # CD48
    "ENSG00000114315",  # HES1
    "ENSG00000189283",  # FHIT
    "ENSG00000105968",  # H2AFV
    "ENSG00000111640",  # GAPDH
    "ENSG00000115850",  # LCK
    "ENSG00000115232",  # ITGA4
    "ENSG00000160255",  # ITGB2
    "ENSG00000114251",  # WNT5A
    "ENSG00000085741",  # WNT11
    "ENSG00000108395",  # TRIM37
    "ENSG00000124767",  # SOD2
    "ENSG00000189058",  # APOD
    "ENSG00000175387",  # SMAD2
    "ENSG00000166949",  # SMAD3
    "ENSG00000141646",  # SMAD4
    "ENSG00000145675",  # PIK3R1 (dup)
    "ENSG00000165480",  # SKP2
    "ENSG00000077150",  # NFKB2 (dup)
    "ENSG00000109320",  # NFKBIE (dup)
    "ENSG00000100906",  # NFKBIA (dup)
    "ENSG00000204389",  # HSPA1A
    "ENSG00000131094",  # CDK11A
    "ENSG00000134058",  # CDK7
    "ENSG00000116478",  # HDAC1
    "ENSG00000196591",  # HDAC2
    "ENSG00000171720",  # HDAC3
    "ENSG00000164961",  # BDKRB2
    "ENSG00000135218",  # CD36
    "ENSG00000125266",  # EFNB2
    "ENSG00000169855",  # ROBO1
    "ENSG00000120156",  # TEK
    "ENSG00000107562",  # CXCL12
    "ENSG00000164399",  # IL3RA
    "ENSG00000011405",  # PIK3C2A
    "ENSG00000163235",  # TGFA
    "ENSG00000115457",  # IGFBP2
    "ENSG00000170242",  # USP47
    "ENSG00000139618",  # BRCA2
    "ENSG00000146648",  # EGFR
    "ENSG00000157764",  # BRAF
    "ENSG00000132155",  # RAF1
    "ENSG00000174775",  # HRAS
    "ENSG00000133703",  # KRAS
    "ENSG00000213281",  # NRAS
    "ENSG00000138798",  # EGF
    "ENSG00000141736",  # ERBB2
    "ENSG00000065361",  # ERBB3
    "ENSG00000178568",  # ERBB4
    "ENSG00000113721",  # PDGFRB
    "ENSG00000134853",  # PDGFRA
    "ENSG00000170581",  # STAT2 (dup)
    "ENSG00000090104",  # RGS1 (dup)
    "ENSG00000116016",  # EPAS1 (dup)
    "ENSG00000100311",  # PDGFB (dup)
    "ENSG00000197461",  # PDGFA (dup)
    "ENSG00000134321",  # RSAD2 (dup)
    "ENSG00000132386",  # SERPINF1
    "ENSG00000074047",  # GLI2
    "ENSG00000163939",  # PBRM1
    "ENSG00000171862",  # PTEN (dup)
    "ENSG00000112715",  # VEGFA (dup)
    "ENSG00000163235",  # TGFA (dup)
    "ENSG00000115457",  # IGFBP2 (dup)
    "ENSG00000138798",  # EGF (dup)
    "ENSG00000100994",  # PYGB (dup)
    "ENSG00000185386",  # MAPK11 (dup)
    "ENSG00000100867",  # DHRS2 (dup)
    "ENSG00000165949",  # IFI27 (dup)
    "ENSG00000151090",  # THRB
    "ENSG00000078549",  # ADCY7 (dup)
    "ENSG00000105329",  # TGFB1 (dup)
    "ENSG00000134058",  # CDK7 (dup)
    "ENSG00000162585",  # FAAP20 (dup)
    "ENSG00000196549",  # MME (dup)
    "ENSG00000112062",  # MAPK14 (dup)
    "ENSG00000141510",  # TP53 (dup)
    "ENSG00000100030",  # MAPK1 (dup)
    "ENSG00000102882",  # MAPK3 (dup)
]


def deduplicate_ids(ids: list[str]) -> list[str]:
    """Return unique IDs preserving order."""
    seen: set[str] = set()
    unique: list[str] = []
    for gid in ids:
        if gid not in seen:
            seen.add(gid)
            unique.append(gid)
    return unique


def submit_id_mapping(ids: list[str]) -> str:
    """Submit an ID mapping job to UniProt and return the job ID."""
    url = f"{UNIPROT_API}/idmapping/run"
    data = urlencode(
        {"from": "Ensembl", "to": "UniProtKB", "ids": ",".join(ids)}
    ).encode()
    req = Request(url, data=data, method="POST")
    try:
        with urlopen(req, timeout=60) as resp:
            result = json.loads(resp.read())
    except HTTPError as exc:
        sys.exit(f"UniProt ID mapping submission failed: {exc.code} {exc.reason}")
    return result["jobId"]


def poll_status(job_id: str, max_wait: int = 300) -> None:
    """Poll until the mapping job is complete."""
    url = f"{UNIPROT_API}/idmapping/status/{job_id}"
    elapsed = 0
    interval = 5
    while elapsed < max_wait:
        try:
            with urlopen(url, timeout=30) as resp:
                status = json.loads(resp.read())
        except HTTPError as exc:
            status_code = getattr(exc, "code", None)
            # Retry only on known transient errors (rate limiting and server errors).
            if status_code is not None and (
                status_code == 429 or 500 <= status_code < 600
            ):
                print(f"  Transient error polling status: {exc.code} — retrying ...")
                time.sleep(interval)
                elapsed += interval
                continue
            # Fail fast on non-retryable errors (e.g. invalid job ID).
            sys.exit(
                f"UniProt ID mapping status check failed: {exc.code} {exc.reason}"
            )
        if "results" in status or status.get("jobStatus") == "FINISHED":
            return
        if "jobStatus" in status:
            print(f"  Status: {status['jobStatus']} ({elapsed}s elapsed)")
        time.sleep(interval)
        elapsed += interval
    raise TimeoutError(f"ID mapping job {job_id} did not finish in {max_wait}s")


def fetch_results(job_id: str) -> list[dict]:
    """Fetch completed mapping results."""
    url = f"{UNIPROT_API}/idmapping/results/{job_id}?format=json&size=500"
    try:
        with urlopen(url, timeout=60) as resp:
            data = json.loads(resp.read())
    except HTTPError as exc:
        sys.exit(f"Failed to fetch mapping results: {exc.code} {exc.reason}")
    return data.get("results", [])


def build_mapping_tables(
    results: list[dict],
) -> tuple[list[dict], list[dict]]:
    """Build forward and reverse mapping tables from UniProt results.

    Forward (ensembl → uniprot): one row per result entry (an Ensembl ID may
    map to more than one UniProt accession, each on its own row).

    Reverse (uniprot → ensembl): one row per UniProt accession.  Multiple
    Ensembl IDs that map to the same UniProt accession are aggregated with
    a semicolon separator so that ``uniprot_id`` remains a unique key.
    """
    forward: list[dict] = []  # ensembl → uniprot (one row per result)

    # Collect uniprot → {ensembl IDs, gene symbols} for aggregation
    reverse_map: dict[str, dict] = {}  # uniprot_id → {"ensembl_ids": [...], "gene_symbols": [...]}

    for entry in results:
        ensembl_id = entry.get("from", "")
        to_entry = entry.get("to", {})
        if isinstance(to_entry, dict):
            uniprot_id = to_entry.get("primaryAccession", "")
            gene_symbol = ""
            genes = to_entry.get("genes", [])
            if genes:
                gene_symbol = genes[0].get("geneName", {}).get("value", "")
        else:
            uniprot_id = str(to_entry)
            gene_symbol = ""

        if not (ensembl_id and uniprot_id):
            continue

        forward.append(
            {
                "ensembl_gene_id": ensembl_id,
                "uniprot_id": uniprot_id,
                "gene_symbol": gene_symbol,
            }
        )

        # Aggregate into reverse map
        if uniprot_id not in reverse_map:
            reverse_map[uniprot_id] = {"ensembl_ids": [], "gene_symbols": []}
        if ensembl_id not in reverse_map[uniprot_id]["ensembl_ids"]:
            reverse_map[uniprot_id]["ensembl_ids"].append(ensembl_id)
        if gene_symbol and gene_symbol not in reverse_map[uniprot_id]["gene_symbols"]:
            reverse_map[uniprot_id]["gene_symbols"].append(gene_symbol)

    # Build reverse rows with semicolon-joined values for one-to-many mappings
    reverse: list[dict] = [
        {
            "uniprot_id": uniprot_id,
            "ensembl_gene_id": ";".join(data["ensembl_ids"]),
            "gene_symbol": ";".join(data["gene_symbols"]),
        }
        for uniprot_id, data in reverse_map.items()
    ]

    return forward, reverse


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    """Write rows to a TSV file."""
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path} ({len(rows)} rows)")


def main() -> None:
    os.makedirs(DATA_DIR, exist_ok=True)

    ids = deduplicate_ids(TNF_SIGNALING_ENSEMBL_IDS)
    print(f"Submitting {len(ids)} unique Ensembl IDs for mapping ...")

    job_id = submit_id_mapping(ids)
    print(f"Job ID: {job_id}")

    print("Polling for completion ...")
    poll_status(job_id)

    print("Fetching results ...")
    results = fetch_results(job_id)
    print(f"Got {len(results)} mappings")

    forward, reverse = build_mapping_tables(results)

    write_tsv(
        DATA_DIR / "ensembl_to_uniprot.tsv",
        forward,
        ["ensembl_gene_id", "uniprot_id", "gene_symbol"],
    )
    write_tsv(
        DATA_DIR / "uniprot_to_ensembl.tsv",
        reverse,
        ["uniprot_id", "ensembl_gene_id", "gene_symbol"],
    )
    print("Phase 1C complete — ID mapping built.")


if __name__ == "__main__":
    main()
