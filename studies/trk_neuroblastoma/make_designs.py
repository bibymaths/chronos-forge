"""Build the pilot's design files from the authors' own records.

Inputs (not in git; download them yourself):
  --s1     Maher et al. 2024 Supplementary Table S1 (41597_2024_3965_MOESM1_ESM.xlsx)
  --s2     Supplementary Table S2 (41597_2024_3965_MOESM2_ESM.xlsx)
           both from https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11467210/supplementaryFiles
  --sdrf   PRIDE's PXD054441_community_annotated.sdrf.tsv (technical columns only)
  --sty-header, --protein-header
           the first line of STY_79.9663.tsv and Proteome_combined_protein.tsv
Writes phospho.sdrf.tsv, protein.sdrf.tsv, adopted_phospho_design.csv and
adopted_protein_design.csv next to this file.

Rules (each one is listed in docs/PILOT.md as confirmed or not):
  * condition: S1/S2 'Cell line' + '+' + the ligand of 'Ligand treatment'.
  * biological replicate: the S1/S2 column ('Biological replicate 1/2/3').
  * technical replicate: the row within a condition (1 = first, 2 = second).
  * time: from 'Ligand treatment' ('0', '10 min NGF', '45 min NGF', '24 h NGF').
  * enrichment: phospho runs (S2) 'enrichment of phosphorylated protein';
    proteome runs (S1) 'no enrichment' (the community SDRF says phospho for all).
  * technical SDRF columns (instrument, label, enzyme, modifications, URIs):
    copied from the community SDRF.
Only the standard library is used.
"""

from __future__ import annotations

import argparse
import csv
import re
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PILOT_CELL_LINE = "SH-SY5Y/NTRK1"
LIGANDS = {"NGF", "BDNF", "NT-3"}


def xlsx_rows(path: Path) -> list[dict[str, str]]:
    z = zipfile.ZipFile(path)
    si = re.findall(r"<si>(.*?)</si>", z.read("xl/sharedStrings.xml").decode(), re.S)
    strings = ["".join(re.findall(r"<t[^>]*>([^<]*)</t>", x)) for x in si]
    sheet = z.read("xl/worksheets/sheet1.xml").decode()
    out = []
    for _, body in re.findall(r'<row [^>]*r="(\d+)"[^>]*>(.*?)</row>', sheet, re.S):
        cells = re.findall(r'<c r="([A-Z]+)\d+"([^>]*)>(?:<f>.*?</f>)?<v>([^<]*)</v>', body)
        out.append({c: (strings[int(v)] if 't="s"' in a else v).strip() for c, a, v in cells})
    return out


def table_runs(path: Path, layer: str) -> list[dict[str, str]]:
    """One dict per run: cell_line, ligand, time, bio, tech, name."""
    runs = []
    cell = ligand = time = ""
    tech = 0
    for row in xlsx_rows(path):
        if row.get("A") and "/" in row["A"]:
            cell = row["A"]
        if row.get("C"):
            t = row["C"]
            if t in ("0", "0.0"):
                time, tech = "0", 0
            else:
                m = re.fullmatch(r"(\d+) (min|h) (\S+)", t)
                if not m:
                    continue
                time, ligand, tech = f"{m.group(1)} {m.group(2)}", m.group(3), 0
        names = {c: row[c] for c in "DEF" if row.get(c) and "_" in row[c]}
        if not names:
            continue
        tech += 1
        for col, name in names.items():
            runs.append(
                {
                    "layer": layer,
                    "cell_line": cell,
                    "ligand": ligand,
                    "time": time,
                    "bio": str("DEF".index(col) + 1),
                    "tech": str(tech),
                    "name": name.lstrip("* ").replace(" ", ""),
                    "removed": "yes" if name.startswith("*") else "",
                }
            )
    # The ligand of the time-0 rows is that of the cell line's other rows.
    by_cell = {r["cell_line"]: r["ligand"] for r in runs if r["ligand"]}
    for r in runs:
        r["ligand"] = r["ligand"] or by_cell[r["cell_line"]]
        assert r["ligand"] in LIGANDS, r
    return runs


def minutes(time: str) -> str:
    if time == "0":
        return "0"
    value, unit = time.split()
    return str(int(value) * (60 if unit == "h" else 1))


def write_sdrf(runs: list[dict[str, str]], sdrf: dict[str, list[str]], header: list[str],
               enrichment: str, out: Path) -> None:
    keep = header[8:24]  # technology type .. comment[file uri], from the community SDRF
    cols = [
        "source name",
        "characteristics[organism]",
        "characteristics[cell line]",
        "characteristics[compound]",
        "characteristics[enrichment process]",
        "characteristics[biological replicate]",
        "assay name",
        *keep,
        "factor value[time]",
    ]
    with out.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in runs:
            row = sdrf[r["name"] + ".d.zip"]
            tech_i = header.index("comment[technical replicate]")
            values = row[8:24]
            values[tech_i - 8] = r["tech"]
            w.writerow(
                [
                    f"{r['cell_line']} {r['ligand']} {r['time']} biological replicate {r['bio']}",
                    "homo sapiens",
                    r["cell_line"],
                    r["ligand"],
                    enrichment,
                    r["bio"],
                    r["name"],
                    *values,
                    r["time"],
                ]
            )


def write_adopted_design(runs: list[dict[str, str]], header_line: str, rename, out: Path) -> None:
    cols = header_line.rstrip("\n").split("\t")
    in_table = [c[: -len(" Intensity")] for c in cols
                if c.endswith(" Intensity") and not c.endswith(" MaxLFQ Intensity")]
    by_name = {rename(r["name"]): r for r in runs}
    with out.open("w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["sample", "condition", "replicate", "tech_replicate", "time", "time_unit",
                    "cell_line", "ligand", "exclude"])
        for s in in_table:
            r = by_name.get(s)
            if r is None:
                w.writerow([s, "not in Supplementary Tables S1/S2", "NA", "", "NA", "min", "",
                            "", "not in the authors' Supplementary Tables S1/S2; design unknown"])
                continue
            if r["removed"]:
                why = "removed by the authors (asterisk in Table S1; Usage Notes)"
            elif r["cell_line"] != PILOT_CELL_LINE:
                why = f"not in the pilot subset ({PILOT_CELL_LINE} only)"
            else:
                why = ""
            w.writerow([s, f"{r['cell_line']}+{r['ligand']}", r["bio"], r["tech"],
                        minutes(r["time"]), "min", r["cell_line"], r["ligand"], why])


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for a in ("--s1", "--s2", "--sdrf", "--sty-header", "--protein-header"):
        p.add_argument(a, type=Path, required=True)
    args = p.parse_args()
    with args.sdrf.open(newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    header, body = rows[0], rows[1:]
    sdrf = {r[header.index("comment[data file]")]: r for r in body}
    phos = table_runs(args.s2, "phospho")
    prot = table_runs(args.s1, "protein")
    pick = [r for r in phos if r["cell_line"] == PILOT_CELL_LINE]
    write_sdrf(pick, sdrf, header, "enrichment of phosphorylated protein", HERE / "phospho.sdrf.tsv")
    pick = [r for r in prot if r["cell_line"] == PILOT_CELL_LINE]
    write_sdrf(pick, sdrf, header, "no enrichment", HERE / "protein.sdrf.tsv")
    write_adopted_design(phos, args.sty_header.read_text().splitlines()[0], lambda n: n,
                         HERE / "adopted_phospho_design.csv")
    write_adopted_design(prot, args.protein_header.read_text().splitlines()[0],
                         lambda n: re.sub(r"[^A-Za-z0-9_]", "_", n),
                         HERE / "adopted_protein_design.csv")


if __name__ == "__main__":
    main()
