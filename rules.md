# rules.md — standing rules for the polarized SIDIS O(α³) project

Read this file at the start of every session and before every stage. Every rule
here is binding. When the user gives a new rule, add it here. When a new rule
conflicts with an older one, tell the user, replace the old rule with the new one,
and log the change in the "Rule changes and conflicts" table at the bottom.

Numbering is stable: a rule keeps its number; a replaced rule is marked
`[replaced by Rnn]` and kept as one line so the history stays readable.

## A. Project goal and scope (user, 2026-10-21)

- **R1. Goal.** Compute polarized large-transverse-momentum SIDIS through the
  third combined order in the couplings: every contribution of order
  `α_s^a α_em^b` with `1 ≤ a+b ≤ 3`, where the two powers of `α_em` carried by
  the exchanged (initial) virtual photon are **not** counted. Pure QCD:
  `α_s^1` (LO), `α_s^2` (NLO), `α_s^3` (NNLO, the new QCD order). Pure QED and
  mixed QCD×QED terms are counted in the same way. "All corrections" and
  "all diagrams" for these powers are in scope: hadronic-side and lepton-side
  QED, and lepton–hadron interference (user answer, 2026-10-21; exact reading
  awaiting user confirmation, see progress.md).
- **R2. Spin content.** Keep the full 4×4 spin response of the reference
  (incoming U,X,Y,H × tagged outgoing U,X,Y,H) and all 9 photon components
  (user choice, 2026-10-21).
- **R3. Symbolic results.** The final partonic F hats are exact symbolic
  expressions with their spin information, in the same form as the reference
  (distributions in `s23` times analytic coefficients). Numbers or numeric
  matrices are never the final result.
- **R4. Reference calculation.** The polarized calculation through `α_s^2` is in
  `polarized_SIDIS/` of
  https://github.com/NonHermitianMatrix/SIDIS_dsigma_till_NLO (pinned at commit
  `4b61b3635f22ed62b51a89075c2873019c6ae421`). Its conventions (BMHV γ5,
  U/X/Y/H basis, photon basis, F1/F2 projections, distribution slots,
  normalization) are inherited unless a tool-validated reason forces a change.

## B. Method and tools (user, 2026-10-21)

- **R5. Framework.** Use the reverse-unitarity framework and the kind of tools the
  reference uses (FeynArts/FeynCalc, Kira, SubTropica). Any tool that is better
  for a stage may be used instead, and the framework may be changed at any time
  if that helps the calculation. Record each change and its reason in PLAN.md.
- **R6. Deterministic resources first.** Use the web and any available resource.
  If a deterministic tool or published machine-readable result exists for a
  step, use it instead of building one.
- **R7. Tools do the physics.** Never derive, simplify, expand, or evaluate a
  physics quantity by hand, in prose, or in a comment. Every physics result comes
  from a tool run and is gated by checks the program itself performs.
  (Inherited from AI_Assisted_SIDIS/CLAUDE.md §15–16.)
- **R8. Ask when the physics is unclear.** If a convention, routing, weight,
  scheme, or step is ambiguous in a way that can change a result, stop and ask
  the user. Record the question and answer in progress.md. (Inherited §17.)

## C. Workspace, cluster, and repository (user, 2026-10-21)

- **R9. Locations.** Local folder:
  `/home/physics/projects/AI_Assisted_SIDIS/polarized_sidis_n3lo`. The local
  machine has little memory and disk, so all calculations run on Hoffman2 in
  `~/polarized_sidis_n3lo` (same name). Large temporary caches go in
  `/u/scratch/r/rushil/polarized_sidis_n3lo_work`. The local folder is a light
  mirror (code, results, notes); heavy caches are not mirrored.
- **R10. Hoffman2 access.** `ssh rushil@hoffman2.idre.ucla.edu`, using the key
  `~/.ssh/hoffman2_key`. Never write the password into any file, script, log, or
  commit. Login nodes: light commands only; all computation goes through `qsub`.
- **R11. GitHub.** The project folder is published to
  `git@github.com:NonHermitianMatrix/polarized_sidis_n3lo.git`. Push from
  Hoffman2 with the deploy key `~/.ssh/polarized_sidis_n3lo_deploy` (SSH host
  alias `github-pol-n3lo`). Never commit secrets or scratch caches.
- **R12. Folder layout.** One folder per partonic channel (`Hqq`, `Hqg`, ...) plus
  `common/` for shared stages. Scripts are named `sNN_<name>.<ext>` with a
  sequential two-digit stage number; each script writes its outputs into
  `sNN_result/`.

## D. Notes (user, 2026-10-21)

- **R13. Research notes.** `notes/` exists locally, on Hoffman2 and in the repo.
  It holds a LaTeX file (`notes/notes.tex`) and its PDF (`notes/notes.pdf`)
  explaining the project, what has been done and what is being done, in detail,
  with relevant graphs.
- **R14. Audience and style.** A reader with barely any QCD knowledge must be able
  to follow every part. Use simple language. Follow published guides to
  scientific writing (Gopen & Swan, "The Science of Scientific Writing", 1990,
  and similar): give context before new information, put the new or important
  idea at the end of the sentence, keep subject and verb close, one idea per
  paragraph, define each term at first use, state the reason for each step.
- **R15. Keep notes current.** Update and rebuild the notes after every completed
  stage or decision, and push them with the stage.

## E. Agent workflow (user, 2026-10-21)

- **R16. Disciplined (RSI) agent loop.** Work as a recursive self-improving
  research agent that follows the loop in PLAN.md: orient → choose the next gated
  stage → review → implement → run on Hoffman2 with a monitor → verify gates →
  record → update notes → push → improve the workflow. Do not stray from the
  stage map; finish as fast as correctness allows.
- **R17. The plan is a living document.** Change PLAN.md whenever problems or
  better methods appear; record what changed and why.
- **R18. No routine permission questions.** Carry out every step a task needs.
  Ask only physics/method questions (R8) or for credentials and account actions
  that cannot be done with configured access.

## F. Inherited operating rules (AI_Assisted_SIDIS/CLAUDE.md, still binding)

- **R19.** Keep `progress.md` (in this folder) as the only live status record;
  update it before and after every step.
- **R20.** Before running a command, write one sentence saying what it is for.
- **R21.** Jobs longer than one minute get a persistent monitor that wakes on
  completion, error, or stall; record launches and wake-ups in progress.md.
- **R22.** If an accepted upstream result is wrong: alert the user, fix it at the
  originating stage, delete the invalid result and dependent caches, regenerate
  and validate before continuing.
- **R23.** Each channel `README.md` is its convention and artifact ledger; read it
  completely before working on that channel and keep it current.
- **R24.** Review a stage's full code and input/output contract before
  submission; bind code and inputs by hash; a finished job is not an accepted
  result until its gates pass.
- **R25.** Wolfram: use up to 8 parallel kernels for independent work. Locally,
  use only Wolfram Engine 15.0
  (`/home/physics/wolframengine/opt/Wolfram/WolframEngine/15.0/Executables/WolframKernel`);
  on Hoffman2 use `module load mathematica`.
- **R26.** Delete disposable test caches after their test; never delete
  production, resume, or provenance caches.
- **R27.** No wrapper/runner scripts merely to launch an existing program
  (a scheduler submission file that `qsub` needs is allowed).

## Rule changes and conflicts

| Date | Rules | Conflict and resolution |
|---|---|---|
| 2026-10-21 | R9 vs AI_Assisted_SIDIS/CLAUDE.md §3 | CLAUDE.md puts all task files in `scripts/`. The user's instruction puts this project in `polarized_sidis_n3lo/` (local and Hoffman2). The user's latest instruction wins; §3 does not apply to this project. |
| 2026-10-21 | R5 vs older memory note "FeynArts banned" | The reference (newer) used FeynArts successfully and the user now allows any tool. R5 wins. |
