# kb/INDEX.md — map of the local knowledge base

Purpose: the agent's context and memory are limited. Durable knowledge lives in these small
topic files; read this index, then only the files the current task needs. Do not re-derive
or re-discover anything recorded here; update the file instead.

## Read order at session start
1. `../rules.md` (binding) — skim the section headings; read a rule in full when it applies.
2. `../progress.md` — **only the "Current state" block** at the top.
3. This index → the files listed for the current stage type (table below).

## Files

| File | Answers the question | Read when |
|---|---|---|
| `stages.md` | Which stages are accepted, where their results are, what consumes them | Choosing or starting a stage |
| `conventions.md` | Kinematics, variables, spin/photon bases, γ5 scheme, normalization, distribution slots, charge bookkeeping | Writing or reviewing any physics code |
| `artifacts.md` | Path, hash, schema and producer of every accepted input/result | Reading or binding an input |
| `channels.md` | The channel list, what each channel contains per coupling tag, channel-specific caveats | Working on a channel |
| `decisions.md` | Every user decision and physics/method Q&A, with dates | Any scope, scheme or convention question |
| `tools.md` | Installed tools: version, path, how to call, known gotchas | Writing code that calls a tool |
| `cluster.md` | Hoffman2 paths, quotas, modules, submission patterns, job history | Submitting, monitoring, syncing |
| `literature.md` | References, what each provides, which are used for checks or inputs | Choosing a method or a validation target |
| `results.md` | Key tool-produced numbers (master counts, sizes, timings, gate outcomes) | Estimating cost, re-planning |
| `lessons.md` | What went wrong before and how to avoid it | Before implementing a stage; after a failure |
| `archive/` | Old entries moved out of files that grew too long | Only when a pointer says so |

## Upkeep rules
- One topic per file; entries are short, dated, and point to the full source (file path on
  Hoffman2, README section, URL) instead of copying it.
- Physics facts enter `conventions.md`/`results.md` only from a tool run or a cited source
  (R7); mark inherited, not-yet-verified items `[inherited, verify in sNN]`.
- Keep each file under ~200 lines. When one grows longer, move old entries to
  `archive/<file>_<YYYYMM>.md` and leave a one-line pointer.
- Update the relevant file in loop step 8 (Record) of WORKFLOW.md; copy kb/ to Hoffman2 with
  the other workflow files.
