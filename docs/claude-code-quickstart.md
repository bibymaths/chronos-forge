# Claude Code CLI quickstart — ChronosForge (Linux / SSH)

## What each piece does

- `CLAUDE.md`: project instructions loaded at session start. It is guidance, not a filesystem security policy.
- `.claude/rules/omics-data-contract.md`: scoped scientific constraints for the relevant code files.
- `.claude/skills/three-layer-migration/SKILL.md`: reusable migration procedure; invoke as `/three-layer-migration`.
- `.claude/skills/validate-omics-contract/SKILL.md`: manually invoked test gate, `/validate-omics-contract`.
- `.claude/agents/omics-science-reviewer.md`: read-only, focused review agent for domain correctness.
- Superpowers (`obra/superpowers`): **separately installed Claude Code plugin**, not a file in this ZIP. It provides brainstorming, planning, TDD, review, and execution workflows.
- `docs/architecture/three-layer-contract.md`: design and scientific correctness constraints (a proposal; not an implemented schema).

## 1. Place files safely

From the repository root, after copying `chronos_claude_three_layer.zip` onto your SSH host:

```bash
cd ~/git/chronos-forge
unzip -l chronos_claude_three_layer.zip
unzip -n chronos_claude_three_layer.zip
find .claude -type f -maxdepth 4 -print
ls -l CLAUDE.md
```

Do not blindly overwrite an existing `CLAUDE.md` or `.claude/` policy. This pack intentionally contains **no** `.claude/settings.json`, hooks, tokens, MCP servers, privileged commands, or user-level config.

## 2. Start Claude Code

```bash
cd ~/git/chronos-forge
command -v claude
claude --version
claude
```

If `claude` is not installed, follow the official CLI installation instructions: https://code.claude.com/docs/en/setup. Authenticate when requested. For a long SSH session consider a stable `tmux` connection, if available, before running Claude.

Claude Code prompt commands begin with `/` **inside Claude**, not your Bash prompt. To check the installation inside Claude: `/doctor`; to see skills: `/skills`; to see loaded instructions: `/memory` (available commands may vary with CLI version).

## 3. Install Superpowers once

Inside the **Claude Code interactive terminal**, enter:

```text
/plugin install superpowers@claude-plugins-official
```

Review what the plugin installs, select the **user** or **local** scope you prefer, and approve installation. If Claude says to reload plugins, do so. Inspect with `/plugin` and `/skills`. Official Superpowers repo: https://github.com/obra/superpowers . Alternative marketplace commands are documented there, but use only one Superpowers installation to avoid duplicates.

## 4. Start with a read-only migration plan

Exit Claude, then launch in plan mode if you want guaranteed review before edits:

```bash
cd ~/git/chronos-forge
claude --permission-mode plan
```

Alternatively use `Shift+Tab` inside Claude until the status bar indicates plan mode. Then paste the **Launch prompt** from `docs/plans/three-layer-migration-brief.md`. This should begin an audit and a plan, not a rewrite.

Review its design decisions, especially: canonical layer `phospho`, gene IDs versus UniProt, legacy `ms` compatibility, baseline and time semantics, and the lack of scientifically validated site-level differential statistics.

## 5. Implement one slice at a time

After approving design, ask Claude in normal edit mode to follow the approved plan with Superpowers' TDD and review steps. Use `/three-layer-migration` if you want to explicitly invoke the project's migration skill. When finished, run `/validate-omics-contract` and review the exact results.

Safest Git workflow:

```bash
cd ~/git/chronos-forge
git status --short
git switch -c feat/omics-three-layer-schema
```

If a migration branch exists already, switch to that branch rather than creating another. Ensure you have committed or safeguarded existing changes before branching. Superpowers may suggest a worktree; it is optional for a single-branch task.

## 6. Validation and handoff

```bash
uv run --locked python -m pytest tests/ -q
uv run --locked python -m pytest integration_tests/ -v --tb=short
nf-test test ms_pipeline/tests/test_ms_pipeline.nf.test --verbose
git diff --check
git status --short
```

These commands check existing scientific-data contracts and synthetic execution; actual MaxQuant, MSstatsPTM or DESeq2 numerical validity needs real-data tests. Do not use destructive clean-up to repair a failed test. Do not push until you have inspected the changed files and authorized a commit/push.

## 7. Optional code navigation tools

Start with Claude Code's native code search and Git tools. CodeGraph, MCP servers, and external indexers are optional, **not prerequisites**. Do not install an unverified third-party server or give it repository/network credentials just to run this migration. Consider such tooling only after identifying a real navigation bottleneck and reviewing the exact repository and access permissions.

## Troubleshooting

- Missing project skill: restart Claude from the repository root and check `/skills`; ensure `SKILL.md` is in `.claude/skills/<name>/` and has valid YAML frontmatter.
- Superpowers not visible: inspect `/plugin` Installed and Errors; follow the plugin installer's reload instruction.
- `CLAUDE.md` not loaded: use `/memory`; check uppercase spelling and current working directory.
- Claude wants to run slow/privileged HPC jobs: decline and remind it of `CLAUDE.md`; only local stub tests should run on the restricted host.
- Always distinguish Bash commands from code or prompts intended for Claude's interactive session.
