# progress.md — live status (only live status record; rule R19)

At session start read **only the Current state block**. The log below is newest first;
read an entry only when the current state points to it.

## Current state (keep ≤ 25 lines; rewrite, do not append)

- **Updated:** 2026-10-22 (after job 15243206)
- **Accepted:** s01–s05. s06 step 1 done (distinct masters RR 1626, RV 615). s06 step 2a: SOFIA not
  applicable. s06 step 2b done (commit 6fa48a2): DE of family rr129 (29 masters) pass Euler scaling,
  mass-shell consistency and integrability at exact points; 14 candidate letters
  (common/s06_result/de_letters_points.txt).
- **s06 step 2c done (37d03a6):** symbolic A built + gates PASS (13 letters); root letter rationalized
  (RationalizeRoots, gate PASS); automatic Libra ε-form NOT reached (job 15243224: no variable with
  linear denominators; two ε-dependent non-factorizing denominators → Kira basis not ε-factorizing).
- **User decision (2026-10-22):** F hats symbolic and as simplified as possible; method chosen (D12):
  d-factorizing basis (findFactorizedBasis 12238a2 + Kira) → Libra ε-form → GPLs. Notes updated (eb159ee).
- **s06 step 2d:** new basis for rr129 found (job 15244048): 29 masters, file s06_ffb/rr129/preferred
  (Kira crashed once at sector 267; core dump deleted; covered by the factorization gate).
- **s06 step 2e done:** DE in the new basis (prepare 15244270, Kira 15244271, matrix 15244272): all gates
  PASS incl. eps_factorized_denominators (0 mixed factors); leaf count 135522 (old basis 239334); 368 targets.
- **s06 step 2f done:** Libra along s on the new basis: 18/20 diagonal blocks in ε-form (attempts 15244316,
  15244345, 15244351; transformation saved in canonical_ffb.m). Remaining: 5×5 block {7..11} has half-integer
  residue eigenvalues (−1/2+5ε at the zero of the root letter, 1/2+2ε at ∞) → needs the root; 2×2 block
  {28,29} has integer + ε eigenvalues but Rookie finds no balance.
- **User (2026-10-22):** read the actual expressions and choose tools from them, no trial elimination.
- **s06 step 2g (inspection, jobs 15244452, 15244456):** block {7..11} = one sector, corner + 4 dotted masters;
  A0 lower-triangular, diag = dlog of letters, M11 diag = −½ dlog P (P = −1+4st+2w−w²) → needs √P normalization;
  16 one-master sectors: A0 = dlog with closed potentials; 2×2 sectors {16,17},{19,20},{23,24},{25,26},{28,29}:
  A0 coupled (need 2×2 rotation; Libra balances worked for {28,29} along s). ε enters via pure-ε factors
  (not removable by ε^k) → constant rescaling (Libra FactorDependence). Only 6 of 18 s-only blocks were ε-form in t,w.
- **UPSTREAM ERROR (found 2026-10-22, R11):** s06 step 2h (s06_eps0_removal.wls) accepted transcendental T entries
  (ArcTanh from integrating √P forms) below the diagonal of sector {7..11}; gates only tested closedness and ε⁰
  vanishing. Invalid downstream: 2l assemble, 2m eps_normalize (deleted .m; logs in s06_result/
  invalid_eps0_transcendental_T/). Not affected: 2k (T = identity on 2×2 blocks). Fix: T accepted only if algebraic,
  log couplings left for the ε rescaling; new gates T_algebraic, eps0_diagonal_removed. Notes paragraph to correct.
- **s06 step 2i:** Libra multivariate on 2×2 sectors: {19,20}, {25,26} ε-form in s,t,w; {16,17}, {23,24} fail.
  R36 inspection (job 15244506, inspect_2x2_steps_ffb.txt): Libra balances along one variable insert non-letter
  factors in the others ((2t−w) after the s-step; (4+s), s, (w−1), (1+s) later) and undo ε-form in other
  variables → univariate balancing is the wrong tool here. Jobs 15244488, 15244510 stopped (qdel).
- **s06 step 2j stopped (user):** CANONICA full system 15244520 (4.5 h, no output, 25 GB) and diagnostic array
  15246738 stopped by qdel. Web/Libra paper (2012.00279 §2 + Tutorial Example 5): multivariate = first variable,
  then later variables with transformations independent of earlier ones. Libra EFormQ tests only linearity in ε →
  strict test now A|ε=0 = 0.
- **s06 step 2k done:** s06_2x2_lee.wls (job 15246755): all five 2×2 sectors A|ε=0 = 0 in s,t,w, integrability
  PASS; A_t^(0), A_w^(0) s-independent as required; T(t,w) rational. Open check: non-letter factor 2t−w (from the
  s-step) in T — must not survive in final denominators.
- **User (2026-10-22):** R37 — README in every folder (script descriptions, final script per step, superseded/
  diagnostic marked, result-file index). Done: root, common, channels, each sNN_result.
- **s06 steps 2h→2l→2m rerun (15247251-3):** 2h corrected: T_algebraic PASS, log couplings [11,7..10] left for
  rescaling; 2l: only non-letter factor √P (a±√P were artifacts of the bad T), 62 off-diagonal blocks; 2m:
  vanishes_at_ep0 PASS but FactorDependence fails again (A/ε ε-dependent). Cause to check: FindInstance only
  imposes order ≥ 1; canonical form needs order exactly 1 for every nonzero entry.
- **R36 inspection done (job 15247278, 11 s; inspect_eps_orders_ffb.txt):** no integer ε powers give order exactly 1
  everywhere (min excess 75, 56 entries above order 1); all offending entries are couplings INTO the five 2×2 sectors
  from lower sectors; their ε-dependence is mixed (e.g. ε²(−1+3ε)(a+bε)/((1+ε)(1+2ε)) with a/b kinematic) → not
  fixable by constant transformations. Diagonal blocks are fine. Needed: off-diagonal block reduction T_IJ(s,t,w,ε)
  (last stage of Lee's algorithm) → CANONICA TransformOffDiagonalBlock / RecursivelyTransformSectors in y-variables,
  verbosity 10, after checking each diagonal block is ε S with S ε-free.
- **s06 step 2n:** attempt 1 (15247283): diagonal blocks ε-form PASS, integrability PASS, but CANONICA rejected the
  input as non-rational: √P → i·q in y-variables (P = −q² there; my square gate ignored the sign). Fix: rescale the
  corner master by i (constant), gate = CANONICA`Private`CheckRationality. Attempt 2 (15247349): rationality PASS,
  sectors 1–6 done, then > 25 min re-deriving sector 7's (already canonical) diagonal block → stopped (qdel).
  Version 2 s06_offdiag2.wls: own sector recursion with CANONICA functions (CalculateNexta, TransformOffDiagonalBlock,
  TransformDlogToEpsForm), diagonal step only for blocks failing CheckEpsForm; per-sector timing + resumable
  progress file. Job 15247641: 19/20 diagonal blocks pass CheckEpsForm (not {7..11}); failed at sector 2
  (TransformDlogToEpsForm: malformed input). R38 smoke test 1 (15247652) found the cause: CalculateNexta is public, called as CANONICA`Private` (undefined →
  unevaluated → wrong dimensions); and the False return was not caught. Fixed + shape guards (okDE) after every call;
  smoke test 2 (15247674, 128 s): sectors 2, 3 reduced in < 1 s each, all shapes correct → PASS.
  Full run 15247698: sectors 2–6 in < 1 s each, then sector 7. R36 diagnostic 15247701 (inspect_sector7_ffb.txt):
  in RationalizeRoots' y the odd letters a±√P become complex (entries y3/((y1−1)²+y3²) = dlog of (y1−1±i y3)) →
  CANONICA (letters over Q) cannot reach dlog form for sector 7. Fix: u-variable from Solve[P == u², s] (P linear
  in s), √P = u, letters real. Smoke test through sector 7 (15247715, 82 s, 4 GB): P = u² PASS, no complex unit,
  13 real letters, 20/20 diagonal blocks pass CheckEpsForm, sectors 2–7 reduced (sector 7 in 5 s) → PASS.
  Full run 15247730: sectors 2–11 done (≤ 4 s each), failed at sector 12 ({16,17}): CANONICA "No solution found. Try
  different Ansatz" for sub-sector 8 (default D-ansatz degrees {0,0}). Fix: ansatz ladder {0,0}…{3,1} per sector
  (DDeltaNumeratorDegree/DenominatorDegree) — replaced (user: no guesswork) by the documented CANONICA procedure
  (arXiv:1705.06252 §2.5: raise DDeltaNumeratorDegree; if 4 fails → no rational T or missing denominators →
  inspect). Run job **15247750**; verify job **15247752** held on it; one monitor. Resume added (user, R40):
  s06_offdiag2.wls restarts after the last saved sector once the saved state passes an exact check (atomic replace).
  Sector-12 equations read (s06_inspect_sector12.wls, job 15247880, inspect_sector12_ffb.txt): all denominator factors
  of the coupling b are letters (none missing from the ansatz); poles up to cubic (non-dlog before D, expected);
  numerators up to total degree ~7 > default 3 → raising DDeltaNumeratorDegree is justified by the equations;
  ε-orders of b 1–4. Main run at 3+1 progressing.
  (Earlier verify 15247734 removed.) s06_verify_canonical.wls:
  end-to-end check T_total^-1(A_u T_total − dT_total) = A_can at exact points, ε-form, integrability; writes
  canonical_rr129_ffb.m. User (2026-10-22): rule R39 (whole-problem fixes, no unnecessary work, web help).
  (SSH master hung once at 16:55; closed with -O exit, one new login.)
- **Self-check:** session cron every 10 min (e46b9801).
- **Open questions to user:** none.

## Log

### 2026-10-22 — s06 step 2c; question to user
**Actions.** Symbolic DE matrix (job 15243214), RationalizeRoots (first call wrong: ParametrizePolynomial on
the letter; deleted, fixed, job 15243217 PASS), Libra automatic attempt (15243224) failed (reasons above).
Committed 37d03a6. **Question.** Master-evaluation route. **Answer.** Symbolic, maximally simplified F hats; pick the
appropriate method from the web and continue (decisions.md D12).

### 2026-10-22 — s06 step 2b done
**Requested.** Continue PLAN (s06 DE for a representative family). **Actions.** Fixed four defects
(loop-momentum products mapped back to family; mass-shell-preserving operator combinations, 7,
rank 4; kinematic rules in FeynCalc internal form; loop variable shadowing t); added Euler
scaling gate; point-based job 15243206: ALLCHECKS PASS; 14 candidate letters. Results, README
ledger committed (6fa48a2); notes, kb updated. **Status.** Complete. **Next.** s06 step 2c.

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
