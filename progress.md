# progress.md — live status (only live status record; rule R19)

At session start read **only the Current state block**. The log below is newest first;
read an entry only when the current state points to it.

## Current state (keep ≤ 25 lines; rewrite, do not append)

- **Updated:** 2026-10-21 14:10 PDT
- **Access:** one ControlMaster connection via nx2 (safe form, WORKFLOW §4).
- **Last accepted stage:** s02_toolchain (commit 4125997).
- **s01_import_reference:** job **15237063** (qw; LFS pull + manifest + hash gates + reload;
  scripts `common/s01_import_reference.{sh,py}`, `s01_reload.wls`); monitor bmmbny0x7.
- **s03_process_inventory:** job **15237049** (qw, 8 slots); monitor bgcno3tzq.
- Earlier jobs 15236630, 15236639 failed in < 1 s (stdin job scripts under csh) — fixed pattern.
- **Next:** accept s01 and s03 → s04_conventions.
- **Open questions to user:** none.

## Log

### 2026-10-21 — access recovered; s02 accepted; s01/s03 running
- Lockout: main address and nx1 blocked after many fresh logins; nx2 open. Switched to one
  ControlMaster connection (Hoffman2 KB). A dropped master caused 3 failed password prompts →
  all commands now carry key + BatchMode + ControlMaster=auto. Pattern pkill incident (R33).
- s02 accepted on hard gates; scripts fixed (polymake gate and PolyLogTools load removed).
- Job shell is csh → first LFS job died ("Illegal variable name"); resubmitted with -S /bin/bash.
- s03 smoke: 374 QGRAF runs in 8 s; six reference channels found at (1,2),(2,2) hadron side;
  extra channel Hqqbarprime (to compare with reference Hqqprime in s01).

### 2026-10-21 — Start; s01_import_reference begun
- 11:00 s02 sources fetched (9 pinned, sha256 in common/s02_result/sources.sha256); build job 15235317
  submitted; monitor bn0t97zxp launched. First clone attempt lost (login-node round-robin; see
  kb/lessons.md); clone relaunched detached on login4, wait task b5i17s4bx.
**Requested.** Start; run until all results are done; monitors for long tasks; efficient code.
**Actions.** Checked Hoffman2: git-lfs 2.10.0 (with git/2.40.0), reference repo public over HTTPS,
slot quota 182/200 used by other jobs, home 49.4/60 GB, scratch 1289/2000 GB. Started reference clone.

### 2026-10-21 — Scope D9 resolved
**Requested.** Count the exchanged photon's vertices in the α_em power; compute both a and b up
to 3. **Actions.** R1 revised (scope (1,2),(2,2),(3,2),(0,3),(1,3),(2,3),(3,3)); D9 resolved, D1
superseded; kb/conventions.md counting; PLAN.md v3 (Block N = (3,2),(2,3); new Block T s17–s21
for (3,3); Block Q at b = 3); kb/stages.md; notes updated. **Status.** Complete; waiting for start.

### 2026-10-21 — Literature: arXiv:2609.13743
**Requested.** User: up to which order does arXiv:2609.13743 compute? **Action.** Read the paper;
recorded scope in kb/literature.md; added it as a Block V numerical check in PLAN.md.
**Status.** Answered. D9 still open.

### 2026-10-21 — Scope question D9
**Requested.** User: why are (3,3), (2,3), … not planned; wants their contributions in the final
cross section. **Action.** Tool-computed bare coupling sizes `α_s^a α_em^b` (python; α_s = 0.1–0.3,
α_em = 1/137.036): (3,3) ~ 4e-10 to 1e-8 vs omitted α_s^4 ~ 1e-4 to 8e-3. Explained that
a+b = 4–6 means N3LO–N5LO-type corrections (up to five-loop 2→2 and 2→7 trees), beyond any
known method; offered options. **Status.** Waiting for the user's choice.

### 2026-10-21 — Workflow set up for RSI operation
**Requested.** QED reading confirmed; use Larin without conflicting with the NLO results;
ignore the parent CLAUDE.md and everything outside the local folder; locally only notes,
rules and agent-workflow files; code/results on Hoffman2 and the repo; organized local
knowledge files for limited memory; set up the workflow, then wait for the start signal.
**Actions.** Deploy key verified (push access). rules.md revised (R1, R9, R25 revised;
R28 Larin consistency, R29 isolation, R30 start signal; Section F flags rules that came
from the old CLAUDE.md). Wrote WORKFLOW.md (loop, contract template, cluster pattern,
monitor, gates, sync, notes, self-improvement, anti-drift). PLAN.md v2 (scheme strategy,
Larin recomputation stage s07 with gate L-G1, renumbered Block L). Created kb/ (index,
stages, conventions, artifacts, channels, decisions, tools, cluster, literature, results,
lessons). Added local CLAUDE.md bootstrap. Moved repo files (README, .gitignore, common/,
channel folders) to Hoffman2 only. Notes updated and rebuilt; repo pushed.
**Status.** Complete. **Next.** Wait for the start signal.

### 2026-10-21 — Workspace setup and plan
**Requested.** Set up local folder, Hoffman2 folder, repo, notes, rules, RSI workflow, plan.
**Actions.** Hoffman2 folders created; tectonic 0.17.0 installed (sha256 verified); deploy
key generated; reference repo read (BMHV, U/X/Y/H 4×4, 9 photon components); web search
(writing guide, NNLO SIDIS literature); rules.md, PLAN.md v1, notes (9 pages, 7 figures)
written and built; first commit on Hoffman2.
**Questions.** QED scope (answer → D1); spin scope (full 4×4 × 9, D5).
**Status.** Complete.
