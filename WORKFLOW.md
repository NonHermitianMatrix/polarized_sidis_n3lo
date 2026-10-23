# WORKFLOW.md — how the agent works (RSI operating manual)

The agent works as a recursive self-improving (RSI) research agent: it runs one disciplined
loop per stage, checks its own results with tools, and improves its own procedures from
what went wrong. This file says *how*; PLAN.md says *what*; rules.md is binding.

## 1. Session start (every session, before anything else)

1. Read `rules.md`, then the "Current state" block of `progress.md`, then `kb/INDEX.md`
   and only the kb files the next stage needs (always `kb/lessons.md` before implementing).
   Read PLAN.md only for the stage at hand. Do not read anything outside this folder
   except Hoffman2, the repo, the reference repo and the web (R29).
2. Check the cluster: `ssh … 'qstat -u rushil; qquota | grep rushil; myquota'`.
   A job listed in progress.md as running must be found in `qstat` or have a finished
   log; reconcile before starting new work.
3. If the user has not given the start signal (R30), only workflow work is allowed.
4. State in one line which stage is next and why, then begin the loop.

## 2. The loop (one iteration = one stage or micro-stage)

| Step | Action | Exit criterion |
|---|---|---|
| 1 Orient | Session start (§1) or continue from progress.md | Next stage named |
| 2 Select | Take the next unblocked stage of PLAN.md §5; prefer the one that removes the largest risk | Stage is on the map (otherwise add it to PLAN.md with a reason first) |
| 3 Contract | Write the stage contract (§3) into the owning README on Hoffman2 | Contract committed |
| 4 Implement | One script `sNN_<name>.<ext>`; reuse `common/` modules | Script reviewed against its contract (R24) |
| 5 Test small | Smallest representative input on a compute node (`qrsh` or short `qsub`) | Gates pass on the small input; test cache deleted (R26) |
| 6 Run | `qsub` sized to the quota (§4), monitor attached at launch (R21) | Job finished |
| 7 Gate | The program checks itself (§5) and writes `sNN_result/checks.json` | All gates `true`; otherwise back to step 3 or 4 |
| 8 Record | progress.md (rewrite Current state + log entry), kb/ (stages, artifacts, conventions, results, cluster job history), folder READMEs on Hoffman2 (R37: script descriptions, final script per step, superseded/diagnostic marked, result-file index), notes (§7), commit + push (§6) | Pushed |
| 9 Improve | Self-improvement step (§8) | kb/lessons.md updated if anything was learned |

Never pass a failed or unchecked result downstream. A job that exits 0 is not accepted
until step 7 passes.

## 3. Stage contract template (goes into the owning README before coding)

```
### sNN_<name> — <one-line purpose>
Coupling tags (a,b): …        Channels: …        γ5 scheme: Larin (R28)
Inputs:  <path> (sha256 …), …
Outputs: sNN_result/<files>   (schema: …)
Method:  <tools and steps, one line each>
Gates:   1. … 2. …            (each checked by the program)
Resources: <slots, h_data, h_rt, expected disk>
Consumers: <later stages that read the outputs>
```

## 4. Cluster operations (Hoffman2)

- **Access discipline (after the 2026-10-21 lockout; Hoffman2 KB recommends ControlMaster).**
  One persistent connection per session through `nx2`, on this project's own socket:
  `ssh -fN -o ControlMaster=yes -o ControlPath=~/.ssh/cm-pol-n3lo.sock -o ControlPersist=10h
  -o ServerAliveInterval=60 -i ~/.ssh/hoffman2_key rushil@nx2.hoffman2.idre.ucla.edu > /dev/null 2>&1 < /dev/null`
  then every command uses the full safe form (never without key/BatchMode — a missing master
  otherwise falls back to password prompts and failed logins):
  `ssh -i ~/.ssh/hoffman2_key -o BatchMode=yes -o ControlMaster=auto -o ControlPath=~/.ssh/cm-pol-n3lo.sock
  -o ControlPersist=10h rushil@nx2.hoffman2.idre.ucla.edu 'bash -s' <<'EOF' … EOF` (script on stdin: no quoting).
  Batch jobs: `qsub -b y -cwd -N sNN_x -j y -o <log in an existing dir> -l h_data=…,h_rt=…
  [-pe shared N] [-v VAR=value,…] /abs/path/program arg1 arg2` — run the program directly; pass
  environment with `-v`. The scheduler re-parses the command in csh and drops inner quotes, so never wrap
  it in `bash -lc "…"` with `;`, `&&` or `env`/`export` (only the first word runs). Scripts on stdin and
  `-S` did not run.
  Never open fresh logins in loops; batch checks into one command; monitors poll at most every
  5 minutes; no hops between login nodes; no retry loops. Long or network work runs as a `qsub`
  job (or a single `nohup bash -c '…' > log 2>&1 < /dev/null &` as the *only* command, so the
  session can close). Never kill, alter or inspect other projects' processes (R33).

- **Sizing (R34).** Read `qquota | grep rushil` before each submission. Prefer array jobs of small
  tasks (`qsub -t 1-N -pe shared 4`), each task taking every N-th piece of the work, over one large
  job; small requests start sooner.
  Request realistic `h_rt` (≤ 24 h on shared nodes) and `h_data`. Never oversubscribe:
  15 workers on 16 slots.
- **Submission without wrapper files (R27).** Submit the stage script directly with the batch-job
  form above. Record the job id in progress.md.
- **Progress markers.** Every script prints one-line markers to its log:
  `PROGRESS <k>/<N>`, `GATE <name> PASS|FAIL`, `DONE`, and lets errors reach the log.
- **Monitor (R21).** At launch, start a local Monitor that every 60–300 s runs
  `ssh … 'qstat -j <id> >/dev/null 2>&1 && echo RUNNING || echo GONE; grep -E "PROGRESS|GATE|DONE|Error|error|Abort|Killed|exceeded" <log> | tail -n 3'`
  and emits a line only on: a new marker, the job leaving the queue, any error pattern,
  or no new marker for longer than the stage's stall threshold. A Monitor expires after
  at most 30 min; re-arm it on expiry until the job leaves the queue. Record launch and
  every wake-up in progress.md.
- **Storage.** Check `myquota` before large jobs. Home (`~`, 60 GB, ~10 GB free) holds code
  and final results; scratch holds caches (scratch may be purged; anything needed later
  is compressed into the stage's result or kept under Git LFS).
- **Tools** live in `~/polarized_sidis_n3lo/.tools/` (small) or
  `/u/scratch/r/rushil/polarized_sidis_n3lo_work/software/` (large), installed by
  `common/s02_toolchain` with recorded versions and checksums (R29).

## 4a. Code checklist (R38) — before every submission

1. **Call patterns from the source.** For every package function: copy the call from its manual, example or
   test; if undocumented, read its definition in the source (arguments, return format, required input form).
   Remember `math -script` passes no arguments (use `-v VAR=...`).
2. **Gate the real property.** E.g. ε-form = (A at ε=0 vanishes) and (A/ε free of ε); a canonical-basis
   transformation must be algebraic; run the tool's own validators (CANONICA `CheckDE`, `CheckRationality`,
   `CheckIntegrability`) before calling it. Never rely on a weaker library predicate (Libra `EFormQ` = linear in ε).
3. **Syntax and protected names.** `SQ_FILE=<abs file> math -script common/s00_syntax_check.wls` must print
   `SyntaxQ ... True` and `Assignments to protected symbols: none` (e.g. `Tr`, `N`, `D`, `C`, `E`, `I` are built-ins).
4. **Smoke test.** Run the new code on the smallest sub-problem (one block, two sectors) as a short job, read its
   output, time it, and extrapolate before the full run.
5. **Structure, not brute force.** Work block by block / sector by sector; evaluate at exact sample points
   (rational points, finite fields) instead of `Together`/`Inverse` on whole symbolic matrices; partition big
   expressions.
6. **Visibility and resume (R40).** Keep tool verbosity on for long calls (CANONICA default 10); print per-unit
   timing; `Put` progress after each unit, and on start resume from the first uncomputed unit after an exact
   consistency check of the saved state against the current inputs.
8. **Editing a script whose job is running:** write the new version to a temporary file and rename it into place
   (atomic replace; the running process keeps reading the old file). Never edit it in place.
7. **Read the expressions first** when a step fails or the method is unclear (R36).

## 5. Gates (every stage applies the ones that fit)

1. Exact reconstruction after every mapping, reduction or substitution.
2. Ward identities (photon, gluon) and Hermiticity of spin/photon matrices.
3. Spin-summed reconstruction equals the unpolarized result.
4. Scheme consistency (R28): no BMHV quantity in a Larin assembly; `n ≤ 2` results
   reproduce the reference after conversion.
5. Pole cancellation (UV, soft, collinear) per spin entry, photon component, charge
   structure and coupling tag; never across channels.
6. Master integrals checked numerically at random physical points to high precision.
7. Native export reloads exactly; hashes of code, inputs and outputs recorded in
   `sNN_result/receipt.json`.

## 6. Sync and git

- Local master copies: `CLAUDE.md`, `rules.md`, `WORKFLOW.md`, `PLAN.md`, `progress.md`,
  `kb/`, `notes/notes.tex`. After editing, copy them to `~/polarized_sidis_n3lo/` with `rsync`
  (named files only; never `--delete`).
- Code and results are written directly on Hoffman2 (scp from the session scratchpad or a
  heredoc over ssh); they are never kept in the local folder.
- Build notes on Hoffman2: `cd ~/polarized_sidis_n3lo/notes && ../.tools/tectonic -X compile notes.tex`;
  copy `notes.pdf` back to the local folder.
- Commit and push from Hoffman2 after every accepted stage and every notes update:
  message `sNN_<name>: <what was accepted>`, author Rushil only, no co-author or AI
  attribution lines (R32). `git push origin main` pushes to GitHub AND GitLab (two push URLs); LFS files are stored
  on GitLab only (kb/cluster.md). Check both with `git ls-remote origin main` / `git ls-remote gitlab main`.
- Before every commit: `module load git/2.40.0; bash common/s00_lfs_sync.sh` — files ≥ 10 MB go to Git LFS (GitLab
  only) by exact path, and each folder with LFS files gets a generated LFS_FILES.md (size, SHA-256, GitLab links,
  how to fetch) that GitHub readers see in place of the content. Core dumps are ignored (`core`, `core.[0-9]*`).

## 7. Notes update (after every step, stage or decision; R13–R15)

The notes are the user's physics/mathematics notebook (R13): no agent, cluster or tooling narrative.

Each stage adds or updates one subsection with: **Context** (what we have, what we do
now, every term defined), **Equation** (the defining relations, written in full),
**Method** (tools and the script name), **Result** (what the tool produced, with the
result file name), **Check** (which gates passed), and a figure when a picture helps (a
diagram, a plot of a result, or the status chart). Update the status chart and the log.
Style check before building: context first, new information last in each sentence,
subject and verb close, one idea per paragraph, no undefined term.

## 8. Self-improvement (step 9 of the loop)

1. Write a kb/lessons.md entry for anything that cost time or caused a failure: symptom,
   cause, fix, and how to avoid it next time.
2. **Promote** a lesson: if it applies to future stages, turn it into a shared `common/`
   module, a gate, or a rule (tell the user if it is a rule change).
3. **Re-plan** (PLAN.md §10): when a gate fails twice for the same reason, when a stage
   takes more than twice its estimate, or when a better method is found. Before adding
   resources, inspect the equations (sizes, repeated factors, structure) and optimize
   the algorithm; keep an exact comparison against the previous accepted output.
4. **Review** every five accepted stages: are rules followed, is the plan still the
   fastest path, are there repeated manual steps that should become shared code?

## 9. Anti-drift and escalation

- Work only on the current stage. Ideas for other stages go into PLAN.md, not into code.
- One script per stage; a better version replaces the old one (history stays in git).
- Ask the user only for genuine physics/method ambiguity (R8) or account actions (R18);
  record the question in progress.md and continue with any independent work meanwhile.
- If a published result or tool output contradicts ours, stop that branch, record both,
  find the cause with tool runs; never adjust a result to match.
- If an accepted upstream result is wrong, follow R22 before anything else.
