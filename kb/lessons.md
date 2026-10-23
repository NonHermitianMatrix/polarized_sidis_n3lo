# lessons.md — self-improvement log (WORKFLOW.md §8)

Format: date — symptom → cause → fix → how to avoid. Promoted lessons say where they went.

## Inherited from the reference calculation (read once, 2026-10-21)

- 2026-10-21 — The reference's `common/` grew 100+ variant scripts for stages s05/s08 →
  each fix became a new file → hard to know which version is accepted → **one script per
  stage; replace, keep history in git** (promoted to WORKFLOW.md §9).
- 2026-10-21 — Wolfram `Put`/`Get` writes short symbol names; a reader without the same
  packages loaded rebinds them to ``Global` `` and patterns silently match nothing →
  load the same packages before `Get` and assert the number of rewrites.
- 2026-10-21 — Tracing all diagram pairs together and taking one global common
  denominator blew intermediate expressions up by orders of magnitude → contract photon
  projectors early, process each diagram pair separately, combine without a global
  `Together`.

## Setup session

- 2026-10-21 — Hoffman2 has OpenSSH without `StrictHostKeyChecking=accept-new` and git
  1.8.3 by default → use `StrictHostKeyChecking=no` for the first GitHub contact and
  `module load git/2.40.0`.
- 2026-10-21 — The first tectonic run downloads its bundle (~2 min) → expect the first
  notes build to be slow; later builds take seconds.
- 2026-10-21 — A scripted multi-replacement edit aborted on one non-matching string after
  the next command already ran on the old file → chain edit and build with `&&` and
  assert all replacements before writing.
- 2026-10-21 — A detached clone looked dead and a cleanup deleted its files mid-write → the
  hostname `hoffman2.idre.ucla.edu` round-robins between login1–4, so `ps` ran on a different
  node than the job → **pin detached login-node work to `login4.hoffman2.idre.ucla.edu`**, start
  it with `setsid nohup … &`, and check processes on that same node. Never delete a directory a
  job may still be writing.
- 2026-10-21 — Entries were dated one day ahead → take dates from `date`, never infer them.
- 2026-10-21 — Batch job waited behind the account's own Collins arrays (173–182/200 slots used) →
  per-user slot quota, not cluster load → **short stages/tests (≤ 8 cores, ≤ 2 h) via `qrsh`**
  (Hoffman2 policy: interactive sessions start in seconds; 1-core sessions guaranteed); long
  production via `qsub` with tight `h_rt`/`h_data` (over-requesting delays start and backfill).
- 2026-10-21 — `math -script` ignores script arguments ($ScriptCommandLine empty) and `Print`
  writes quoted strings → pass inputs via environment variables; print gate lines with
  `WriteString["stdout", …]`.
- 2026-10-21 — FORM 5.0.2 link failed (zstd wrapper needs zlib ≥ 1.2.9; system zlib older) →
  configure `--without-zstd --without-flint`.
- 2026-10-21 — SubTropica requires polymake; none on Hoffman2 or conda-forge → pinned
  `docker://polymake/nightly@sha256:f6ca9ec8…` pulled with Apptainer.
- 2026-10-21 — `pkill -f "ssh .*hoffman2"` killed SSH connections of the user's separate Collins
  session (and possibly its remote `continue_grouped_finite.py`) → pattern kills hit other work →
  **only kill exact PIDs/job ids this project started (R33)**; record PIDs/job ids at launch.
- 2026-10-21 — SSH to all Hoffman2 login addresses began timing out at TCP connect → most likely a
  firewall block of this machine's IP after many SSH logins (60 s polling loops, node hops,
  retries, repeated hung sessions) → **plain one-shot SSH, one connection at a time, ≥ 5 min
  polling (WORKFLOW §4)**. Also: `cd X && nohup … &` backgrounds the whole list and keeps the
  session's stdout open → put `nohup` first or wrap the list in `bash -c`.
- 2026-10-21 — Compiled QGRAF and drafted code in the local scratchpad → user: do not fill local
  memory → **all builds/tests/drafts on Hoffman2 only (R9)**; scratchpad emptied.
- 2026-10-21 — ControlMaster dropped; a bare `ssh -o ControlPath=…` fell back to password prompts (3
  failed logins) → always pass `-i key -o BatchMode=yes -o ControlMaster=auto` with the ControlPath.
- 2026-10-21 — `qsub -b y bash -lc "…$(…)…"` failed with "Illegal variable name" in 0.7 s → the Grid
  Engine job shell is csh → `qsub -S /bin/bash` with the job script on stdin.
- 2026-10-21 — `qsub -S /bin/bash` with the job script on stdin exited 1 in < 1 s (3 jobs wasted); a
  relative `-o` without `-cwd` wrote to $HOME → **only `qsub -b y -cwd … bash -lc "bash /abs/script.sh"`
  with absolute log path in an existing directory, no `$` in the command** (WORKFLOW §4).
- 2026-10-21 — Job started 1 min after `sed -i` replaced its script: "No such file" on the compute
  node (NFS directory-entry caching of the renamed file) → wait ≥ 2 min after replacing a script before
  submitting, or edit in place.
- 2026-10-21 — In batch jobs `module load python/3.9.6` did not take effect (system Python 3.6 ran) and the
  3.9 binary cannot start without its module library path → **job scripts use `/usr/bin/python3` (3.6)
  and 3.6-compatible code** (no `capture_output`); verify other module tools inside the job.
- 2026-10-21 — Edited s05_families.wls in place while job 15238221 was running from it; Mathematica
  -script reads incrementally, so the shifted text can garble the rest of that run → never edit a script a
  running job reads; copy it or wait. Also: FCLoopFindSubtopologies on 491 families gave 56,758 candidates and
  the mapping onto them ran > 1.5 h on one kernel → complete first, map complete families, let Kira handle
  subsectors.
- 2026-10-21 — `qsub -b y … bash -lc "a; b"` and `bash -lc "env V=x prog"`: csh drops the inner quotes, so
  bash ran only `export`/`env` and the rest ran without the variable (step B used ~/.Mathematica FeynCalc
  10.2.1 instead of the project copy, same version; the s05 fast job never saw S05_MODE; C1 ran nothing) →
  **run the program directly and pass variables with `qsub -v`**.
- 2026-10-21 — Used `pkill -f "s06_de.wls"` (project-unique pattern, but still a pattern kill) → violates
  R33 → kill only exact PIDs/job ids; a qrsh started in the background of a short ssh session dies with it
  → long runs only via qsub.
- 2026-10-21 — Kira kira2math failed: Fermat rejects capital letters in variable names ('Q2') → name kinematic
  variables in lower case (qq). After renaming, FireFly reloaded stale checkpoints (ff_save, firefly_saves)
  and crashed (std::out_of_range) → clear all Kira/FireFly state (results, tmp, sectormappings, ff_save,
  firefly_saves) whenever the configuration changes. Kira needs r >= number of lines of the top sector.
- 2026-10-21 — DE chain "passed" every gate with 0 masters (the masters file had been deleted with the
  Kira state) → gates were vacuous on empty input → **every stage gates its input size against the
  known count** (e.g. masters == 29) before other gates; read inputs from files clean-ups never touch.
- 2026-10-22 — DE assembly killed at 16 GB (exit 137) after 33 min: whole-expression Expand of reduced
  derivatives and full symbolic matrix products → build coefficient tables and matrices entry by entry
  with Together per entry, check identities at exact rational points, print a marker after each stage.
- 2026-10-22 — `Table[…, {t, targets}, …]` used the kinematic symbol t as loop variable; inside the loop every t
  in the kinematic rules became a GLI, corrupting the coefficient table (and inflating memory) → **never use
  physics symbols (s, t, w, p, q, …) as loop or pattern variables**; use tt, ii, kk.
- 2026-10-22 — FCLoopGLIDifferentiate w.r.t. an external vector leaves loop-momentum scalar products
  outside the GLIs; FCLoopFindTopologies(PreferredTopologies) wraps them as FCGV["GLIProduct"] →
  FCLoopFromGLI → FCLoopFindTopologies → FCLoopApplyTopologyMappings[…, {{}, {topo}}] turns them into GLIs;
  gate: no GLI outside the family and no loop-momentum Pair left. Without it the operator system is
  inconsistent (≈200 nonzero residuals per row).
- 2026-10-22 — Kinematic rules written as SPD[a,b] -> … did not match FeynCalc's internal Pair[Momentum[a,D],…]
  objects produced by ExpandScalarProduct/Contract; external scalar products survived and later got D
  numeric → **always Join rules with FCI[rules]**, and gate with an exact identity (Euler scaling
  Σ v·∂_v M = (2D − 2Σindices) M).
- 2026-10-22 — RationalizeRoots: `ParametrizePolynomial[l]` parametrizes the surface l = 0; to remove
  sqrt(l) call `RationalizeRoot[Sqrt[l]]` and gate that l becomes a square.
- 2026-10-22 — Libra in batch: only ChangeVar, Rookie, FactorOut, Transform are scriptable (VisTransformation is
  interactive). Rookie needs all denominators linear in the variable and no ε-dependent denominators; a
  Laporta (Kira) master basis gave ε-dependent non-factorizing denominators → choose an ε-factorizing basis first.
- 2026-10-22 — findFactorizedBasis `getNewBasis` takes the Kira command as a list {exe, "opts"} (not one string);
  a wrong call loops 700 iterations in ~1 min and leaves a bad `problematicSectors` resume file → delete the work dir.
- 2026-10-22 — background monitors: never put `~` in a remote path inside a local variable (expands locally);
  use the absolute /u/home/... path and treat ssh errors separately from job state.
- 2026-10-22 — Kira 3.1 aborts (`select_masters: File 'preferred' not found`) if the preferred_masters file is
  missing; create an empty one before findFactorizedBasis. Monitors must EXIT on a failure signature (an
  echoed line from a background loop never wakes the session).
- 2026-10-22 — Libra batch ε-form: Rookie needs the block's denominators passed normalized to x + c (4th arg);
  FactorOut needs a generic ε value (μ=−1 failed on 2×2 blocks, μ=1/3 worked); reject singular FactorOut
  transforms (a singular one can make EFormQ return True spuriously); compose T = T0.T1.T2 explicitly.
- 2026-10-22 — (user) Read the actual DE matrix entries before choosing a canonicalization tool. For rr129 the
  ε=0 part showed directly: dlog diagonals (rational normalizations), −½ dlog P (needs √P → no rational balance can
  work), coupled 2×2 sectors (rotation). Trial-and-error with Rookie variants wasted four jobs.
- 2026-10-22 — Libra balances (Rookie/single-vector) are univariate: in a 3-variable system each balance along one
  variable brings in point differences as new non-letter factors in the others and can undo ε-form there. For
  multivariate rational systems use CANONICA (ansatz in the alphabet); rationalize roots first.
- 2026-10-22 — Libra `EFormQ[m, ε]` only tests linearity in ε (A0 + ε A1 passes); the ε-form test is A|ε=0 = 0.
  Multivariate (Libra paper §2): reduce variable 1 first; for later variables use only transformations independent
  of the earlier ones. CANONICA at VerbosityLevel 3 prints nothing for hours — keep default verbosity (10).
- 2026-10-22 — (user) Write code suited to the equations: sector transformations are block-diagonal, so invert and
  transform block by block (never a symbolic 29×29 Inverse). Don't over-invest in speed beyond such structural wins.
- 2026-10-22 — Syntax-check every new .wls before submission: SQ_FILE=<file> math -script syntaxq.wls (scratch helper,
  SyntaxQ on the file text; light, login node). math -script passes no arguments — use environment variables.
- 2026-10-22 — A gauge transformation for a canonical basis must be ALGEBRAIC: gate T free of Log/ArcTanh/PolyLog.
  Integrating a closed form with √P gave ArcTanh in T (step 2h) and passed all other gates; caught only by reading
  the expressions two steps later.
- 2026-10-22 — RationalizeRoots variables can make P = −q²: then √P = i q and CANONICA (heads allowed: Integer, List,
  Plus, Power, Rational, Symbol, Times) rejects the system. Gate with CANONICA`Private`CheckRationality itself and
  rescale the √P-normalized master by i.
- 2026-10-22 — (user: "too many mistakes") Web check: use the package's own manual/examples/tests for call patterns
  (CANONICA Tests/, manual.nb; TransformNextSector source shows the off-diagonal call order); symbolic Together on big
  rational expressions is the known bottleneck (FiniteFieldSolve 2311.01671, FiniteFlow 1905.08019) → sample at exact
  points / finite fields, partition. Checklist now rule R38 / WORKFLOW §4a.
- 2026-10-22 — Mathematica package contexts: a function with a ::usage before Begin["`Private`"] is public (Pkg`f);
  calling Pkg`Private`f creates an undefined symbol and the call stays unevaluated silently. Check with grep for
  "^f::usage" and guard every result's shape (head, dimensions) before passing it on.
- 2026-10-22 — Choose the root-rationalizing variables so that √P = +u (real): for P linear in one variable, solve
  P = u² for it. RationalizeRoots' generic 3-variable chart gave P = −q², which makes the odd letters a±√P complex
  and blocks CANONICA (alphabet over Q).
- 2026-10-22 — CANONICA off-diagonal D-ansatz (arXiv:1705.06252 §2.5): denominators = irreducible factors of the
  coupling block b (powers bounded by b), numerators = monomials of total degree ≤ 3+δN (DDeltaNumeratorDegree).
  "No solution" = ansatz too small OR no rational T exists (arXiv:1611.01087). Documented remedy: raise δN only.
- 2026-10-22 — A variable named Tr (built-in trace, Protected) broke s06_inspect_ut_rr129 silently past SyntaxQ.
  common/s00_syntax_check.wls now also lists assignments/definitions to protected symbols; run it before every job.
- 2026-10-22 — Libra FactorDependence on symbolic matrices can return a kinematics-dependent matrix; applied as a
  constant (no dT term) it breaks integrability. Call it on matrices sampled at rational points (Libra tutorial) and
  gate the result free of the kinematic variables.
- 2026-10-22 — Libra Rookie needs denominators linear in the chosen variable; a letter quadratic and irreducible in
  every variable defeats it → hand such sectors to CANONICA's diagonal step (ansatz in all variables).
- 2026-10-22 — findFactorizedBasis reads 'preferred' as Mathematica expressions: Kira master-file lines with
  '# sector' comments become garbage (#1 slots) and make Kira crash repeatedly. Seed with bare integrals only, or
  start the search from an empty file (as for rr129).
- 2026-10-23 — A running bash job keeps executing the OLD script after an atomic replace (os.replace → new inode):
  rr154/rr49 (submitted before the runner seeding fix) still seeded 'preferred' with '# sector' lines; on fallback the
  old start_ffb fed them to findFactorizedBasis ('# 268' → 268*#1) → 62 Kira core dumps. A fix reaches only jobs
  submitted after it: resubmit (or plan for) jobs started with the old script.
- 2026-10-23 — Grid Engine maxvmem is sampled: it misses short peaks (Kira at a FireFly prime-field change). Never
  lower h_data below a request that is known to have worked; rr154 Kira was SIGKILLed at 32 GB.
- 2026-10-23 — A step with rc 0 and no failed gate is not a success: KiraImportResults 'File not found' passed as done.
  Require positive evidence (ALLCHECKS PASS, output file present, Kira exit 0).
- 2026-10-23 — findFactorizedBasis can accept a non-d-factorizing sector: it normalizes masters by sample-point weights
  before comparing two points, which hides a d-root that moves with the kinematics (rv126 sector 467). Always gate the
  symbolic DE (eps_factorized_denominators); repair with s06_fix_basis.wls (Smirnov–Smirnov replacements).
