# rules.md — standing rules for the polarized SIDIS O(α³) project

**Authority.** The user's current instruction first, then this file. Nothing else is an
authority for this project (R29). Read this file at the start of every session and before
every stage.

When the user gives a new rule, add it here. When a new rule conflicts with an older one,
tell the user, replace the old rule with the new one, and log the change in the table at the
bottom. Rule numbers are stable; a replaced rule keeps its number with the new text.

## A. Project goal and scope

- **R1. Goal.** (Revised 2026-10-21.) Compute polarized large-transverse-momentum SIDIS
  for every cross-section term `α_s^a α_em^b` with `a ≤ 3` and `b ≤ 3`, where `b` **includes**
  the two powers of `α_em` from the exchanged photon. The scope is therefore
  (1,2), (2,2), (3,2), (0,3), (1,3), (2,3), (3,3) [(0,2) has no large-`q_T` term]. All
  diagrams for these powers are in scope: hadronic-side QED, lepton-side QED, lepton–quark
  boxes, and photon-initiated or photon-tagged channels if the process inventory produces
  them. All these contributions enter the final cross section.
- **R2. Spin content.** Keep the full 4×4 spin response of the reference (incoming
  U,X,Y,H × tagged outgoing U,X,Y,H) and all 9 photon components. (User, 2026-10-21.)
- **R3. Symbolic results.** The final partonic F hats are exact symbolic expressions with
  their spin information, in the same form as the reference (distributions in `s23` times
  analytic coefficients). Numbers or numeric matrices are never the final result.
- **R4. Reference calculation.** The polarized calculation through `α_s^2` is in
  `polarized_SIDIS/` of https://github.com/NonHermitianMatrix/SIDIS_dsigma_till_NLO
  (pinned commit `4b61b3635f22ed62b51a89075c2873019c6ae421`). Its conventions (U/X/Y/H
  basis, photon basis, F1/F2 projections, distribution slots, normalization) are inherited
  unless a tool-validated reason forces a change. Its γ5 scheme (BMHV) is replaced by R28
  for new work.

## B. Method and tools

- **R5. Framework.** Use the reverse-unitarity framework and the kind of tools the
  reference uses (FeynArts/FeynCalc, Kira, SubTropica). Any tool that is better for a stage
  may be used instead, and the framework may be changed at any time if that helps the
  calculation. Record each change and its reason in PLAN.md.
- **R6. Deterministic resources first.** Use the web and any available resource. If a
  deterministic tool or published machine-readable result exists for a step, use it.
- **R7. Tools do the physics.** Never derive, simplify, expand, or evaluate a physics
  quantity by hand, in prose, or in a comment. Every physics result comes from a tool run
  and is gated by checks the program itself performs.
- **R36. Read the expressions, then solve with definite tools.** (User, 2026-10-22.) When a step
  fails or its tool choice is unclear, first print and read the actual mathematical expressions
  involved (matrices, coefficients, denominators, residues, solutions) and choose the method from
  their structure, instead of trial-and-error over tool variants. All solving (integration,
  transformations, reductions, checks) is still done by definite tools (Mathematica, Libra, Kira,
  FeynCalc, ...), never by hand (R7). Record what the expressions showed and why the method follows.
- **R38. Correct and fast code at once.** (User, 2026-10-22.) Before any cluster submission, go through the code
  checklist in WORKFLOW.md §4a: copy call patterns from the tool's own manual, examples and tests; read the
  source of any function whose signature is not documented; gate the defining property itself and the tool's own
  input validators; syntax-check; smoke-test on the smallest sub-problem with timing before the full run; use the
  structure of the equations (blocks, sectors, sampling at exact points) instead of whole-matrix symbolic algebra;
  keep tool progress output on and save resumable progress per unit.
- **R39. Whole-problem fixes, no unnecessary work.** (User, 2026-10-22.) Do not overcomplicate: do only what the
  current step needs. Use the internet (papers, manuals, package sources and tests) wherever it can help. When
  something fails, or before running anything new, read the entire relevant code and the entire expressions
  involved, list every issue that may occur, and fix them all in one revision, instead of fixing one issue per run.
  All mathematics is still done by determinate tools (R7, R36). No guesswork (user, 2026-10-22): every choice of
  method, option or parameter comes from the documentation, papers, package source/tests or the expressions
  themselves, reasoned through, never from trying variants until something works.
- **R40. Never waste computed results; resume from the latest uncomputed unit.** (User, 2026-10-22.) Every
  long computation saves its results per unit (sector, family, channel, order, ...) as soon as each unit is done,
  and a rerun starts from the first unit not yet computed. A saved state is reused only after an exact,
  tool-checked consistency test against the current inputs (else it is ignored and the reason logged). Stage
  outputs are reused by later stages and never recomputed unless an upstream error invalidates them (R11).
- **R8. Ask when the physics is unclear.** If a convention, routing, weight, scheme, or
  step is ambiguous in a way that can change a result, stop and ask the user. Record the
  question and answer in progress.md.
- **R28. γ5 scheme: Larin, consistent with the NLO results.** (User, 2026-10-21.)
  All new work uses the Larin scheme. Pieces that are combined must never mix schemes:
  1. Every lower-order input that enters a higher-order assembly (lower-order
     coefficients kept to higher powers of ε, Born tensors in collinear counterterms,
     one-loop pieces in two-loop renormalization) is recomputed in the Larin scheme. A
     BMHV quantity from the reference is never inserted into a Larin assembly.
  2. Splitting kernels and the finite renormalization that converts Larin to the MS̄
     helicity convention are taken in the matching Larin form, for every spin entry
     that needs one; which entries need it is decided by tool runs.
  3. Consistency gate: the recomputed `n ≤ 2` final F hats (Larin, then converted) must
     equal the reference final F hats (BMHV, then converted) exactly, for every spin,
     photon and distribution entry, before any `n = 3` assembly uses Larin inputs.
  4. Final F hats of all orders are exported in one common final scheme, the same one the
     reference uses for its final export, so new and old results add consistently.

## C. Workspace, cluster, and repository

- **R9. Locations.** (Revised 2026-10-21.)
  - *Local folder* `/home/physics/projects/AI_Assisted_SIDIS/polarized_sidis_n3lo` holds
    only the rules, the agent-workflow files (`CLAUDE.md`, `WORKFLOW.md`, `PLAN.md`,
    `progress.md`), the knowledge base `kb/` (R31) and the notes (`notes/notes.tex`,
    `notes/notes.pdf`).
  - *Hoffman2* `~/polarized_sidis_n3lo` holds everything: all code, results, logs, channel
    and common folders, notes, and copies of the workflow files. Large temporary caches go
    in `/u/scratch/r/rushil/polarized_sidis_n3lo_work`.
  - *GitHub repo* receives the Hoffman2 folder (code, results, notes, workflow files),
    except caches and tools.
  - Do not fill the local machine (user, 2026-10-21): no local builds, tool tests, downloads,
    clones or draft code, even in the session scratchpad. Write code directly on Hoffman2;
    keep the scratchpad empty except for momentary transfer files, deleted right after use.
  - The local workflow files and notes source are edited locally and copied to Hoffman2;
    the local copy is the master for them. Code and results are written and kept only on
    Hoffman2.
- **R10. Hoffman2 access.** `ssh rushil@hoffman2.idre.ucla.edu` with the key
  `~/.ssh/hoffman2_key`. Never write the password into any file, script, log, or commit.
  Login nodes: light commands only (editing, git, qsub, small file transfers, building the
  notes); all computation goes through `qsub`.
- **R11. GitHub.** `git@github.com:NonHermitianMatrix/polarized_sidis_n3lo.git`, pushed
  from Hoffman2 with the deploy key `~/.ssh/polarized_sidis_n3lo_deploy` (host alias
  `github-pol-n3lo`; use `module load git/2.40.0`). Never commit secrets, caches or tools.
- **R32. Authorship.** (User, 2026-10-21.) Only the user appears as author on GitHub. Commits
  are authored and committed as `Rushil <rushilsaraswat@g.ucla.edu>` and carry **no**
  `Co-Authored-By` or other AI attribution lines.
- **R37. A README in every folder.** (User, 2026-10-22.) Every folder of the repository (root, `common/`,
  each channel folder, each `sNN_result/`) has a `README.md` with human-readable descriptions: what each script
  does, its inputs and outputs, how to run it, and, for every step, which script is the **final** one to use;
  superseded, diagnostic and failed-attempt scripts are marked as such with the reason. Each result folder's
  README says what every file is. READMEs are updated in the same commit as any new or changed script or result.
- **R33. Never interfere with the user's other work.** (User, 2026-10-21.) Stop or modify only
  processes, jobs and files this project created, identified by their exact PID/job id/path.
  Never use pattern-based `pkill`/`killall`/`qdel`, never touch other projects' jobs, sessions
  or folders. One task at a time: finish it, then move to the next.
- **R34. Small jobs for fast scheduling.** (User, 2026-10-21.) Prefer several small jobs (array jobs
  with few cores each, e.g. 4) over one large job, so work starts and finishes sooner.
- **R35. Continuous operation.** (User, 2026-10-21.) Continue automatically. Every running job has a
  monitor (completion, failure, stall), and a recurring self-check every 10 minutes (session cron)
  reviews all jobs and continues the next step. Re-create the cron at the start of each session
  (it is session-only and expires after 7 days).
- **R12. Folder layout.** One folder per partonic channel (`Hqq`, `Hqg`, ...) plus
  `common/` for shared stages. Scripts are named `sNN_<name>.<ext>` with a sequential
  two-digit stage number; each script writes its outputs into `sNN_result/`.
- **R29. Isolation.** (User, 2026-10-21.) Ignore everything outside this local folder,
  including the parent `CLAUDE.md` files (outdated) and memories or files from other
  projects. Exceptions: Hoffman2 and the GitHub repo of this project (R9, R11), the
  reference repo (R4), and the web (R6). On Hoffman2, do not use or depend on other
  projects' folders; install tools in this project's own space.

## D. Notes

- **R13. Research notes.** (Revised 2026-10-21.) `notes/notes.tex` and `notes/notes.pdf` exist locally,
  on Hoffman2 and in the repo. They are the user's own research notebook, written as if kept by the
  user (author Rushil Saraswat): physics and mathematics only — every definition, equation,
  derivation step (as produced by the tools), reason, motivation and result, with graphs. After each
  step's physics comes its calculation in detail (user, 2026-10-21): what we do, which tool/version/
  settings and inputs we use, what we get, and which checks pass; failed attempts with their reason.
  No agent workflow, cluster, scheduler or bookkeeping content (that lives in WORKFLOW.md and kb/).
- **R14. Audience and style.** A reader with barely any QCD knowledge must be able to
  follow every part. Use simple language. Follow published guides to scientific writing
  (Gopen & Swan 1990 and similar): context before new information, the important idea at
  the end of the sentence, subject and verb close together, one idea per paragraph, every
  term defined at first use, the reason for each step stated.
- **R15. Keep notes current and complete.** (Strengthened by the user, 2026-10-21.) Every step,
  however small, goes into the notes as it happens: what was done, the equations (written in full,
  as produced by the tools), the reason for each choice, the motivation for the next step, problems
  met and how they were solved, and the numbers obtained. Update and rebuild the notes after every
  step (not only after accepted stages) and push them with it.

## E. Agent workflow

- **R16. RSI agent loop.** Work as a recursive self-improving research agent that follows
  WORKFLOW.md. Do not stray from the stage map in PLAN.md; finish as fast as correctness
  allows.
- **R17. The plan is a living document.** Change PLAN.md whenever problems or better
  methods appear; record what changed and why.
- **R18. No routine permission questions.** Carry out every step a task needs. Ask only
  physics/method questions (R8) or for account actions that cannot be done with configured
  access.
- **R31. Knowledge base.** (User, 2026-10-21.) Context and memory are limited, so durable
  knowledge is kept in small topic files under `kb/` (map: `kb/INDEX.md`). Read the index
  and only the files relevant to the task; record new knowledge there instead of
  re-deriving or re-discovering it. `progress.md` keeps a short "Current state" block at the
  top, which is the only part read routinely.
- **R30. Start signal.** (User, 2026-10-21.) Calculation stages begin only when the user
  says to start. Until then only workflow setup is done.

## F. Working rules adopted from the old setup

These rules came from the parent `CLAUDE.md`, which the user declared outdated (R29). They
are kept as this project's own working rules because they support R3, R7 and R16. The user
may strike any of them.

- **R19.** `progress.md` is the only live status record; update it before and after every
  step. The kb files are durable ledgers (accepted stages, artifacts, decisions), not live
  status.
- **R20.** Before running a command, write one sentence saying what it is for.
- **R21.** Jobs longer than one minute get a persistent monitor that wakes on completion,
  error, or stall; record launches and wake-ups in progress.md.
- **R22.** If an accepted upstream result is wrong: alert the user, fix it at the
  originating stage, delete the invalid result and dependent caches, regenerate and
  validate before continuing.
- **R23.** Each channel `README.md` on Hoffman2 is its convention and artifact ledger; read
  it completely before working on that channel and keep it current.
- **R24.** Review a stage's full code and input/output contract before submission; bind
  code and inputs by hash; a finished job is not an accepted result until its gates pass.
- **R25.** (Revised 2026-10-21.) Wolfram runs only on Hoffman2 (`module load
  mathematica`), with up to 8 parallel kernels for independent work.
- **R26.** Delete disposable test caches after their test; never delete production,
  resume, or provenance caches.
- **R27.** No wrapper/runner scripts merely to launch an existing program (a scheduler
  submission file that `qsub` needs is allowed).

## Rule changes and conflicts

| Date | Rules | Conflict and resolution |
|---|---|---|
| 2026-10-21 | R9 vs parent CLAUDE.md §3 | CLAUDE.md put task files in `scripts/`; the user put this project in `polarized_sidis_n3lo/`. User wins. |
| 2026-10-21 | R5 vs old memory note "FeynArts banned" | The user allows any tool. R5 wins. |
| 2026-10-21 | R1 | QED reading confirmed by the user; "awaiting confirmation" removed. |
| 2026-10-21 | R1 (revised) vs old R1 | Old: `1 ≤ a+b ≤ 3` with the exchanged photon not counted. New (user): `a ≤ 3`, `b ≤ 3` with the exchange counted in `b`. Drops two/three-extra-photon terms; adds (3,3), which needs N3LO-type integrals (Block T). |
| 2026-10-21 | R28 (new) vs R4 | Larin replaces BMHV for new work; R28 adds the no-mixing rules and the consistency gate against the reference. |
| 2026-10-21 | R9 (revised) vs old R9 | Old R9 made the local folder a mirror of code and results. New R9: locally only rules, workflow files and notes; code and results only on Hoffman2 and in the repo. |
| 2026-10-21 | R29 (new) vs R19–R27, R7, R8 | The parent CLAUDE.md is ignored. Rules that came from it are kept as own working rules (Section F) and reported to the user, who may strike them. |
| 2026-10-21 | R32 (new) vs harness default attribution | The default added a `Co-Authored-By: Claude` trailer; the user wants only themselves as author. R32 wins. Existing commits keep the trailer until the user approves a history rewrite (force-push was blocked by the permission system). |
| 2026-10-21 | R33 (new) | Added after a pattern-based `pkill` also killed SSH connections of the user's Collins session. |
| 2026-10-21 | R25 (revised) | Local Wolfram Engine use removed (nothing runs locally). |
| 2026-10-21 | R31 (new) vs R19 | kb/ files could duplicate status; resolved: progress.md stays the only live status, kb/ holds durable ledgers only. |
| 2026-10-21 | R29 vs plan to reuse Kira/Fermat/SubTropica in another project's scratch folder | Tools are reinstalled in this project's own space. |
| 2026-10-22 | R36 (new) vs R7 | No conflict: R36 allows reading expressions to diagnose and choose a method; R7 still forbids solving by hand. |

| 2026-10-22 | R37 (new) vs R23 | R23's per-channel convention ledger stays; R37 adds human-readable script/result guides to every folder. |
| 2026-10-22 | R38 (new) vs R24, R36 | Extends R24 (review before submission) and R36 (read expressions) with a concrete pre-submission checklist. |
| 2026-10-22 | R39 (new) vs R36, R38 | Consistent: R39 adds 'fix all foreseeable issues per revision' and 'no unnecessary work' to R36/R38. |
| 2026-10-22 | R40 (new) vs R26 | Consistent: R26 keeps resume/provenance caches; R40 makes per-unit saving and verified resume mandatory. |
