"""``Raw``: one study, its steps, and what they produced.

    from chronosforge import Raw
    raw = Raw("studies/trk_neuroblastoma.toml")
    raw.check(); raw.fetch(); raw.phospho(); raw.protein(); raw.mrna(); raw.exports(); raw.release()

Every method returns ``self`` except :meth:`exports`, which returns a table.
``dry_run=True`` prints every command and file and writes nothing. A step is
skipped when it finished and its inputs (SHA-256), parameters and versions are
unchanged; ``again=True`` runs it anyway. A failed or interrupted step resumes
(Nextflow ``-resume``, FragPipe ``--resume``).
"""

from __future__ import annotations

import os
import shutil
import tempfile
from pathlib import Path
from typing import Any

from . import checks
from .adopt import check as check_adopted
from .design import Design, read_design
from .engines import Plan
from .engines import fetch as fetch_engine
from .engines import fragpipe as fragpipe_engine
from .engines import maxquant as maxquant_engine
from .engines import quantms as quantms_engine
from .engines import rnaseq as rnaseq_engine
from .errors import NotReadyError, StepError
from .ledger import FINISHED, Ledger, sha256_file
from .mrna import write_long_table
from .ptmcurve import NO, YES, design_text, inspect, reads
from .record import assemble, publish_command, release_target
from .runner import Command, capture, run, say, show
from .schema import PINNED_COMMITS
from .study import Study, load_study
from .table import Table

EXPORT_COLUMNS = ("layer", "file", "read by ptmcurve today", "study.data.add")


def _add_line(layer: str, file: Path, design: Path | None) -> str:
    d = f', design="{design}"' if design else ""
    return f'study.data.add("{layer}", "{file}"{d})'


class Raw:
    """A study and its steps. See the module docstring."""

    def __init__(
        self, study: str | os.PathLike[str], dry_run: bool = False, again: bool = False
    ) -> None:
        self.study: Study = load_study(study)
        self.dry_run = dry_run
        self.again = again
        self.outdir = self.study.outdir
        self.ledger = Ledger(self.outdir / ".chronosforge" / "ledger.json")
        self.findings: list[checks.Finding] = []
        self._engines: list[str] | None = None
        self._designs: dict[str, Design] = {}

    # ── helpers ────────────────────────────────────────────────────────────
    def _flags(self, dry_run: bool | None, again: bool | None) -> tuple[bool, bool]:
        return (self.dry_run if dry_run is None else dry_run), (
            self.again if again is None else again
        )

    def _gate(self, step: str, dry: bool) -> None:
        if self.study.status == "rejected":
            raise StepError(
                f"{self.study.path}: status is 'rejected' ({self.study.rejection_reason}); "
                f"{step} does not run"
            )
        if self.study.status == "pending" and not dry:
            raise StepError(
                f"{self.study.path}: status is 'pending'; {step} runs with dry_run=True only "
                "until a person sets status = 'approved' (see ChronosForge_Curation_Reference.md)"
            )

    def _container_engines(self) -> list[str]:
        if self._engines is None:
            _, self._engines = checks.tool_findings(self.study, needs_nextflow=False)
        return self._engines

    def design(self, layer: str) -> Design:
        if layer not in self._designs:
            self._designs[layer] = read_design(self.study, layer)
        return self._designs[layer]

    def _execute(self, key: str, plan: Plan, dry: bool, again: bool) -> dict[str, Any] | None:
        """Show, then (unless dry) run a plan. Returns the ledger entry, or None in a dry run."""
        for note in plan.notes:
            say(f"note: {note}")
        for b in plan.blockers:
            say(f"BLOCKED: {b}")
        if dry:
            say(f"dry run of {key}: nothing is written or started")
            for w in plan.writes:
                say(f"would write {w.path} ({w.why}):")
                text = w.text if len(w.text) < 4000 else w.text[:4000] + "\n[...]\n"
                print(text, end="" if text.endswith("\n") else "\n", flush=True)
            for c in plan.commands:
                show(c)
            return None
        if plan.blockers:
            raise StepError(f"{key} cannot run here:\n  - " + "\n  - ".join(plan.blockers))
        absent = [p for p in plan.inputs if not p.exists()]
        if absent:
            listed = "\n  - ".join(str(p) for p in absent[:20])
            more = f"\n  ... and {len(absent) - 20} more" if len(absent) > 20 else ""
            raise NotReadyError(f"{key}: {len(absent)} input(s) missing:\n  - {listed}{more}")
        say(f"{key}: computing SHA-256 of {len(plan.inputs)} input(s) (cached when unchanged)")
        sums = self.ledger.checksums(plan.inputs)
        fp = self.ledger.fingerprint(sums, plan.params, plan.versions)
        decision = self.ledger.decide(key, fp, again)
        if decision == "skip":
            say(f"{key}: skipped; it finished and nothing changed (again=True runs it anyway)")
            return self.ledger.entry(key)
        commands = plan.commands
        if decision == "resume" and plan.resume is not None:
            say(f"{key}: the last attempt did not finish; resuming")
            commands = plan.resume()
        elif again and self.ledger.entry(key):
            say(f"{key}: running again (again=True)")
        for w in plan.writes:
            w.path.parent.mkdir(parents=True, exist_ok=True)
            w.path.write_text(w.text, encoding="utf-8")
        nf_version = ""
        if any(c.argv[0] == "nextflow" for c in commands):
            _, text = capture(["nextflow", "-version"])
            nf_version = " ".join(text.split())
        record = {
            "engine": plan.engine,
            "commands": [c.shown() for c in commands],
            "params": plan.params,
            "versions": plan.versions,
            "tag_commits": {k: PINNED_COMMITS[k] for k in plan.versions if k in PINNED_COMMITS},
            "nextflow_version": nf_version,
            "profile": self.study.profile_for(plan.engine),
            "input_sha256": sums,
            "outdir": str(plan.outdir),
            "files_written": {str(w.path): sha256_file(w.path) for w in plan.writes},
        }
        self.ledger.start(key, fp, record)
        status = 0
        for c in commands:
            for d in (c.cwd,):
                if d:
                    d.mkdir(parents=True, exist_ok=True)
            status = run(c).exit_status
            if status != 0:
                break
        extra: dict[str, Any] = {}
        if status == 0 and plan.after is not None:
            try:
                extra = plan.after()
            except StepError as exc:
                self.ledger.finish(key, 1, {"error": str(exc)})
                raise
        self.ledger.finish(key, status, extra)
        if status != 0:
            raise StepError(
                f"{key} failed (exit {status}); fix the cause and run it again to resume"
            )
        say(f"{key}: finished")
        return self.ledger.entry(key)

    # ── steps ──────────────────────────────────────────────────────────────
    def check(self) -> Raw:
        """Print everything that is missing, all at once."""
        uses_nf = any(
            layer.engine not in ("fragpipe", "maxquant") for layer in self.study.layers.values()
        )
        uses_nf = uses_nf or any(
            r.run_accession for r in (self._safe_design("mrna") or Design("", Path(), [])).runs
        )
        tools, engines = checks.tool_findings(self.study, needs_nextflow=uses_nf)
        self._engines = engines
        inputs, designs = checks.input_findings(self.study)
        self._designs.update(designs)
        self.findings = [
            checks.status_finding(self.study),
            *tools,
            *checks.pipeline_findings(self.study, engines),
            *checks.disk_findings(self.study),
            *inputs,
            *checks.gate_findings(self.study, designs),
        ]
        print(f"check {self.study.id} ({self.study.path})")
        for f in self.findings:
            print(f"  {f}")
        missing = [f for f in self.findings if f.level == checks.MISSING]
        warns = [f for f in self.findings if f.level == checks.WARN]
        print(f"{len(missing)} missing, {len(warns)} warnings")
        return self

    def _safe_design(self, layer: str) -> Design | None:
        if layer not in self.study.layers:
            return None
        try:
            return self.design(layer)
        except Exception:
            return None

    @property
    def ok(self) -> bool:
        """True when the last check() found nothing missing."""
        return bool(self.findings) and not any(f.level == checks.MISSING for f in self.findings)

    def fetch(self, *only: str, dry_run: bool | None = None, again: bool | None = None) -> Raw:
        """Download what the designs and adopted tables name.

        ``only`` limits it to some of ``phospho``, ``protein``, ``mrna``, ``adopt``.
        """
        dry, again_ = self._flags(dry_run, again)
        self._gate("fetch", dry)
        wanted = set(only) or {"phospho", "protein", "mrna", "adopt"}
        designs = {k: self.design(k) for k in self.study.layers if k in wanted}
        plans: list[tuple[str, Plan]] = []
        pride = fetch_engine.pride_plan(self.study, designs, self.outdir)
        if pride:
            plans.append(("fetch:pride", pride))
        if "mrna" in designs:
            ngs = fetch_engine.fetchngs_plan(
                self.study, designs["mrna"], self.outdir, False, self._container_engines()
            )
            if ngs:
                plans.append(("fetch:fetchngs", ngs))
        if "adopt" in wanted and self.study.adopt:
            plans.append(("fetch:adopt", self._adopt_fetch_plan()))
        if not plans:
            say("fetch: nothing to download")
        for key, plan in plans:
            self._execute(key, plan, dry, again_)
        return self

    def _adopt_fetch_plan(self) -> Plan:
        cmds: list[Command] = []
        for name, a in sorted(self.study.adopt.items()):
            if a.file.is_file():
                continue
            if not a.url:
                raise StepError(
                    f"adopt.{name}: {a.file} is missing and no url is given; download it yourself"
                )
            # The study gives the exact URL, so no PRIDE file listing is needed (that
            # listing can be slow enough for pridepy to time out). The MD5 check
            # against PRIDE's checksum list follows in after().
            cmds.append(
                Command(
                    ("curl", "-fL", "--create-dirs", "-o", str(a.file), a.url),
                    why=f"fetch adopt.{name}: {Path(a.url).name}",
                )
            )

        pride_files = {
            Path(a.url).name: a.file
            for a in self.study.adopt.values()
            if a.url and "pride" in a.url
        }

        def after() -> dict[str, Any]:
            extra: dict[str, Any] = {
                "sha256": {
                    str(a.file): sha256_file(a.file)
                    for a in self.study.adopt.values()
                    if a.file.is_file()
                }
            }
            pride = self.study.accessions.get("pride", ())
            if pride_files and pride:
                local = next(
                    (
                        p.parent / f"{pride[0]}-checksum.tsv"
                        for p in pride_files.values()
                        if (p.parent / f"{pride[0]}-checksum.tsv").is_file()
                    ),
                    None,
                )
                sums = fetch_engine.pride_checksums(pride[0], local=local)
                extra.update(
                    fetch_engine.raise_on_mismatch(fetch_engine.verify_md5(pride_files, sums))
                )
            return extra

        return Plan(
            step="fetch",
            engine="curl",
            outdir=self.outdir,
            commands=cmds,
            params={n: a.url for n, a in self.study.adopt.items()},
            notes=[] if cmds else ["adopted tables are already on disk"],
            after=after,
        )

    def _ms(self, layer_name: str, dry_run: bool | None, again: bool | None) -> Raw:
        dry, again_ = self._flags(dry_run, again)
        self._gate(layer_name, dry)
        if layer_name not in self.study.layers:
            raise StepError(f"{self.study.path}: no [layers.{layer_name}] table")
        layer = self.study.layers[layer_name]
        design = self.design(layer_name)
        if layer.engine == "fragpipe":
            plan = fragpipe_engine.plan(self.study, layer, design, self.outdir, False)
        elif layer.engine == "maxquant":
            plan = maxquant_engine.plan(self.study, layer, design, self.outdir, False)
        else:
            plan = quantms_engine.plan(
                self.study, layer, design, self.outdir, False, self._container_engines()
            )
        self._execute(layer_name, plan, dry, again_)
        return self

    def phospho(self, dry_run: bool | None = None, again: bool | None = None) -> Raw:
        """Search and quantify the phospho-enriched runs (FragPipe, MaxQuant or quantms)."""
        return self._ms("phospho", dry_run, again)

    def protein(self, dry_run: bool | None = None, again: bool | None = None) -> Raw:
        """Search and quantify the unenriched runs."""
        return self._ms("protein", dry_run, again)

    def mrna(self, dry_run: bool | None = None, again: bool | None = None) -> Raw:
        """Run nf-core/rnaseq, then write the gene-level long table for ptmcurve."""
        dry, again_ = self._flags(dry_run, again)
        self._gate("mrna", dry)
        if "mrna" not in self.study.layers:
            raise StepError(f"{self.study.path}: no [layers.mrna] table")
        design = self.design("mrna")
        fetch_dir = self.outdir / "fetch" / "fetchngs" / "results"
        try:
            plan = rnaseq_engine.plan(
                self.study, design, self.outdir, False, self._container_engines(), fetch_dir
            )
        except NotReadyError:
            if not dry:
                raise
            say("mrna: the FASTQ files are not downloaded yet; showing the plan without them")
            plan = rnaseq_engine.plan(
                self.study,
                Design("mrna", design.file, [r for r in design.runs if r.fastq_1]),
                self.outdir,
                False,
                self._container_engines(),
                fetch_dir,
            )
        out = self.outdir / "exports"

        def after() -> dict[str, Any]:
            tables = sorted(plan.outdir.rglob("salmon.merged.gene_tpm.tsv"))
            if len(tables) != 1:
                raise StepError(
                    f"expected one salmon.merged.gene_tpm.tsv under {plan.outdir}, found "
                    f"{len(tables)}: {[str(t) for t in tables]}"
                )
            report = write_long_table(tables[0], design, out)
            for line in report.lines():
                say(f"mrna: {line}")
            return {
                "tpm_table": str(tables[0]),
                "long_table": str(out / "mrna_long.csv"),
                "long_table_report": report.lines(),
            }

        plan.after = after
        self._execute("mrna", plan, dry, again_)
        return self

    def adopt(
        self,
        layer: str,
        file: str | os.PathLike[str] | None = None,
        dry_run: bool | None = None,
        again: bool | None = None,
    ) -> Raw:
        """Record a table somebody else produced as ``layer`` (source, SHA-256, tool version)."""
        dry, again_ = self._flags(dry_run, again)
        self._gate(f"adopt {layer}", dry)
        if layer not in self.study.adopt:
            raise StepError(f"{self.study.path}: no [adopt.{layer}] table; add one")
        a = self.study.adopt[layer]
        path = Path(file).resolve() if file else a.file
        key = f"adopt:{layer}"
        if dry:
            say(f"dry run of {key}: would record {path}")
            say(f"  source: {a.source}; tool: {a.tool} {a.tool_version}; design: {a.design}")
            return self
        report = check_adopted(a, path)
        digest = sha256_file(path)
        if a.sha256 and a.sha256 != digest:
            raise StepError(f"{path}: SHA-256 {digest} differs from adopt.{layer}.sha256")
        params = {"source": a.source, "url": a.url, "tool": a.tool, "file": str(path)}
        sums = {str(path): digest, str(a.design): sha256_file(a.design)}
        versions = {a.tool: a.tool_version}
        fp = self.ledger.fingerprint(sums, params, versions)
        if self.ledger.decide(key, fp, again_) == "skip":
            say(f"{key}: already recorded and unchanged")
            return self
        ready = report.read_by_ptmcurve == YES
        self.ledger.start(
            key,
            fp,
            {
                "engine": "adopt",
                "commands": [],
                "params": params,
                "versions": versions,
                "input_sha256": sums,
                "design": str(a.design),
                "file": str(path),
            },
        )
        self.ledger.finish(
            key,
            0,
            {
                "ready": ready,
                "read_by_ptmcurve": report.read_by_ptmcurve,
                "why": report.why,
                "design_samples": report.design_samples,
                "table_samples": report.table_samples,
                "table_samples_not_in_design": len(report.table_samples_not_in_design),
                "design_kept": report.design_kept,
                "design_excluded": report.design_excluded,
            },
        )
        say(
            f"{key}: recorded {path.name} (sha256 {digest[:12]}...); "
            f"{report.design_samples} design samples of {report.table_samples} in the table "
            f"({report.design_kept} kept, "
            f"{sum(report.design_excluded.values())} excluded with a reason); "
            + ("ready for ptmcurve" if ready else f"not read by ptmcurve: {report.why}")
        )
        return self

    def status(self) -> Raw:
        """Print each step's last state."""
        steps = self.ledger.steps()
        print(f"status {self.study.id} ({self.study.status}); outputs in {self.outdir}")
        names = [*self.study.layers, *(f"adopt:{n}" for n in self.study.adopt)]
        for key in sorted(set(names) | set(steps)):
            e = steps.get(key)
            if e is None:
                print(f"  {key:16} not run")
                continue
            print(
                f"  {key:16} {e['status']:9} {e.get('engine', ''):12} started {e['started']} "
                f"ended {e.get('ended') or '-'} exit {e.get('exit_status')}"
            )
        return self

    def _outputs(self) -> list[tuple[str, Path, Path | None]]:
        """(layer, file, design) for everything produced so far."""
        steps = self.ledger.steps()
        out: list[tuple[str, Path, Path | None]] = []
        exports = self.outdir / "exports"
        for name, layer in self.study.layers.items():
            e = steps.get(name)
            if not e or e["status"] != FINISHED:
                continue
            if name == "mrna":
                out.append((name, Path(e["long_table"]), None))
                continue
            design = self.design(name)
            results = Path(e["outdir"])
            if layer.engine in ("fragpipe", "maxquant"):
                # FragPipe renames experiments; MaxQuant keeps the sample name.
                names = (
                    {r.sample: fragpipe_engine.experiment_name(r.sample) for r in design.runs}
                    if layer.engine == "fragpipe"
                    else None
                )
                dpath = exports / f"{name}_design.csv"
                files = (
                    [Path(p) for p in e.get("site_tables", [])]
                    if name == "phospho"
                    else [Path(e["protein_table"])]
                    if e.get("protein_table")
                    else []
                )
            else:
                names = None
                dpath = exports / f"{name}_design.csv"
                files = [results / "qpx"] if (results / "qpx").exists() else [results]
            dpath.parent.mkdir(parents=True, exist_ok=True)
            dpath.write_text(design_text(design, names), encoding="utf-8")
            out += [(name, f, dpath) for f in files]
        for name in self.study.adopt:
            e = steps.get(f"adopt:{name}")
            if e and e["status"] == FINISHED:
                out.append((name, Path(e["file"]), Path(e["design"])))
        return out

    def exports(self) -> Table:
        """What was produced, whether ptmcurve reads it today, and how to add it."""
        rows: list[tuple[str, ...]] = []
        notes: list[str] = [
            "study.data.add(...) is the form the owner asked for; no such function was found "
            "in phoskintime, chronosptm, ptmweave or phoskintime-core (unverified)"
        ]
        for layer, file, design in self._outputs():
            verdict, why = reads(file)
            rows.append((layer, str(file), verdict, _add_line(layer, file, design)))
            if verdict != YES:
                notes.append(f"{layer}: {file.name}: {why}")
            if verdict == YES:
                notes.append(f"{layer}: {inspect(file)}")
        for name, lay in self.study.layers.items():
            if lay.engine == "quantmsdiann":
                notes.append(f"{name}: {quantms_engine.QPX_FASTA_NOTE}")
        produced = {r[0] for r in rows}
        for name in dict.fromkeys([*self.study.layers, *self.study.adopt]):
            if name not in produced:
                notes.append(f"{name}: nothing produced yet")
        table = Table(EXPORT_COLUMNS, rows, notes)
        if rows:
            table.to_csv(self.outdir / "exports" / "exports.csv")
        return table

    def release(self, dry_run: bool | None = None) -> Raw:
        """Finalise a finished, validated run through hpc_storage. Never overwrites a release."""
        dry, _ = self._flags(dry_run, None)
        self._gate("release", dry)
        dest, ledger_dir, ids = release_target(self.study)
        steps = self.ledger.steps()
        layers = set(self.study.layers) | set(self.study.adopt)
        done = {k.removeprefix("adopt:") for k, e in steps.items() if e["status"] == FINISHED}
        unfinished = sorted(layers - done)
        if unfinished:
            raise NotReadyError(f"release: no finished step for {unfinished}; run them first")
        failed = sorted(k for k, e in steps.items() if e["status"] != FINISHED)
        if failed:
            raise NotReadyError(f"release: steps not finished: {failed}")
        if dest.exists():
            raise StepError(f"release: {dest} exists; set a new release.version")
        files: dict[str, list[Path]] = {"exports": [], "tables": [], "reports": []}
        for _layer, file, design in self._outputs():
            files["exports" if file.parent.name == "exports" else "tables"].append(file)
            if design and design not in files["exports"]:
                files["exports"].append(design)
        exports_csv = self.outdir / "exports" / "exports.csv"
        self.exports()
        if exports_csv.is_file():
            files["exports"].append(exports_csv)
        for side in (
            "mrna_gene_ids.tsv",
            "mrna_zero_tpm.tsv",
            "mrna_left_out.tsv",
            "mrna_report.txt",
        ):
            p = self.outdir / "exports" / side
            if p.is_file():
                files["reports" if side.endswith(".txt") else "exports"].append(p)
        files["reports"].append(self.ledger.path)
        if dry:
            say(f"dry run of release: would publish to {dest} with ledger in {ledger_dir}")
            for sub, ps in files.items():
                for p in ps:
                    say(f"  {sub}/{p.name}  <- {p}")
            return self
        stage_root = Path(tempfile.mkdtemp(prefix="release-", dir=self.outdir))
        stage = stage_root / ids["version"]
        try:
            assemble(self.study, steps, stage, dest, ids, files)
            result = run(publish_command(stage, dest, ledger_dir))
        finally:
            shutil.rmtree(stage_root, ignore_errors=True)
        if result.exit_status != 0:
            raise StepError(f"release failed (exit {result.exit_status}); nothing was published")
        say(f"released {dest}")
        return self

    # ── info ───────────────────────────────────────────────────────────────
    def __repr__(self) -> str:
        return f"Raw({str(self.study.path)!r})"


__all__ = ["Raw", "NO", "YES"]
