# PLAN.md — stage map and agent loop

Living document (rules R16–R17). Last revised: 2026-10-21 (v1, initial plan).
Every change records its date and reason in the "Plan changes" table at the end.

## 1. Target in one paragraph

We compute the partonic hard coefficients ("F hats") of polarized SIDIS at large
transverse momentum, `e + N(spin) → e + h + X` with the observed parton tagged
with spin, for every coupling order `α_s^a α_em^b` with `1 ≤ a+b ≤ 3`. The
exchanged photon's two powers of `α_em` are not counted (R1). Each F hat is a 4×4
spin matrix (incoming U,X,Y,H × outgoing U,X,Y,H) for each of 9 photon
components (R2). It is written as exact distributions in `s23 = w`
(`δ(w)`, `[ln^k(w)/w]_+`, and a regular part) times symbolic functions (R3).

## 2. Order inventory

`n = a + b` is the order beyond the exchanged photon.

| n | (a,b) | Contents | Status |
|---|---|---|---|
| 1 | (1,0) | QCD LO: γ* a → b c, one gluon or quark recoils | Done in reference |
| 1 | (0,1) | Direct-QED LO: γ* q → q γ (observed parton recoils against a photon) | New |
| 2 | (2,0) | QCD NLO | Done in reference (finite part only) |
| 2 | (1,1), (0,2) | Mixed and pure QED at NLO; includes lepton-side QED × LO | New |
| 3 | (3,0) | QCD NNLO: two-loop (VV), one-loop real (RV), double real (RR) | New, hardest |
| 3 | (2,1), (1,2), (0,3) | Mixed and pure QED at NNLO, hadronic and lepton side | New |

Key structural fact used throughout: photons and gluons are both massless vector
bosons, so the same integral families and master integrals serve every `(a,b)`
with the same topology. Only couplings, colour/charge factors and the absence of
photon self-couplings differ. Diagrams are therefore generated once with
coupling tags, and the integral machinery is built once per topology.

Lepton-side QED (radiation off the electron, and boxes with two bosons between
the electron and a quark) breaks the simple "leptonic tensor × hadronic tensor"
product. It is handled with collinear QED factorization (lepton PDFs/FFs in MS̄)
and lepton–hadron hard coefficients. These carry extra kinematic variables. They
form their own sub-branch (stage block Q below).

## 3. Agent loop (one iteration = one stage or micro-stage)

1. **Orient.** Read `rules.md`, `progress.md`, this plan, and the owning
   channel/common `README.md`. Check `qstat` for running jobs.
2. **Select.** Take the next unblocked stage on the map (Section 5). Prefer the
   stage that removes the largest remaining risk. Do not start work that is not
   on the map; first add it here with a reason.
3. **Contract.** Write the stage contract into the owning README *before*
   coding: inputs (with hashes), outputs (`sNN_result/`), conventions, and the
   tool-checkable gates.
4. **Implement.** One script `sNN_<name>`; reuse shared modules in `common/`.
   A variant replaces the old script (old versions live in git history, not as
   extra files). This avoids the reference's script sprawl.
5. **Test small.** Run on the smallest representative input (one diagram pair,
   one projection) on a compute node. Delete the disposable test cache (R26).
6. **Run.** Submit with `qsub` on Hoffman2, sized to the slot quota; attach a
   monitor at launch (R21).
7. **Gate.** The program asserts its own checks (Section 6). Exit code 0 is not
   acceptance.
8. **Record.** Update progress.md, the README ledger (artifact hashes,
   conventions), the notes (rebuild PDF), commit and push.
9. **Improve (self-improvement step).** Write down what slowed or broke the stage
   in "Lessons" (Section 9). If a fix generalizes, move it into a shared
   `common/` module or a rule. If a stage takes more than twice its estimate,
   stop and diagnose the equations (structure, sizes, repeated factors) before
   adding resources.

## 4. Tool chain (initial choice; may change per R5)

| Task | Primary tool | Cross-check / fallback |
|---|---|---|
| Diagram generation with coupling tags (gluon + photon, up to 2 loops) | QGRAF | FeynArts (used in reference) for diagram counts |
| Dirac, colour and spin-projector algebra | FORM (speed at 2 loops) | FeynCalc on small subsets |
| Integral family mapping, symmetries | Kira / LiteRed2 | own exact reconstruction checks |
| IBP reduction | Kira 3.1 + FireFly (installed on Hoffman2) | FIRE |
| Canonical differential equations | Libra / INITIAL / CANONICA | — |
| Boundary values, region expansion | asy (FIESTA), Mellin–Barnes | AMFlow numerics |
| Analytic integration of parameter integrals | SubTropica / HyperInt (installed) | — |
| Polylogarithm algebra, simplification | PolyLogTools, HPL | numerical evaluation via GiNaC |
| Numerical checks of masters (high precision) | AMFlow | pySecDec / FIESTA |
| Splitting kernels, scheme conversion | published machine-readable files (MVV FORM files etc.), checked by moments | — |
| Notes | LaTeX via tectonic 0.17.0 (`.tools/`, sha256-pinned) | — |

## 5. Stage map

Shared stages live in `common/`, channel stages in each channel folder. Each
stage has a number, a contract and gates. "Gate" items are checks the program
must pass.

### Block F — foundations
- **common/s01_import_reference** — pin the reference commit; import its accepted
  conventions, spin/photon bases, Born tensors and LO/NLO F hats with hashes.
  Gate: hashes match; reload; reproduce the LO hats with a tool run.
- **common/s02_toolchain** — install/verify QGRAF, FORM, FireFly, LiteRed2,
  Libra, PolyLogTools, AMFlow on Hoffman2; reuse Kira 3.1, Fermat,
  SubTropica 1.2.10. Gate: each tool's own test problem.
- **common/s03_process_inventory** — QGRAF enumerates all partonic processes and
  diagrams for every `(a,b)`, `n ≤ 3`; classify by incoming parton, tagged parton,
  charge structure (`e_q^2`, `e_q e_q'`, `Σe_q`, `n_f`…) and photon-initiated or
  photon-tagged routes. Creates the final channel list and folders. Gate: the
  `n ≤ 2` QCD inventory reproduces the reference channels exactly.
- **common/s04_conventions** — extend the reference spin/photon basis to new
  external states (real photons, leptons). Fix the γ5 scheme (decision D2).
  Gate: spin-sum reconstruction, Hermiticity, projector normalization.

### Block R — feasibility of the hardest integrals (front-loaded)
- **common/s05_rr_rv_families** — define the cut integral families: RR = tree with
  three cut propagators, RV = one loop with two cut propagators, with the tagged
  momentum fixed. Run Kira on the top sectors. Gate: complete reduction of a
  representative integrand; master counts recorded.
- **common/s06_master_function_class** — derive differential equations in the
  invariants (incl. `w`); try a canonical (ε-factorized) form; read off the
  alphabet. Gate: canonical form found and alphabet rationalized, or a recorded
  fallback (algebraic letters, or a series-in-`w` representation that stays
  symbolic). This decides the cost of the whole project; the plan is
  re-estimated after it.

### Block L — cheap new sectors at n ≤ 2 (reuse the reference machinery)
- **s07_direct_qed_lo** `(0,1)` per affected channel. Gate: abelian limit of the
  reference LO with colour→charge replacement.
- **s08_mixed_nlo** `(1,1)`, `(0,2)` hadronic side. Same masters as reference NLO.
  Gate: pole cancellation per component; `(0,2)` equals the abelianized `(2,0)`
  where the diagram sets correspond.
- **s09_nlo_eps_depth** — re-evaluate all `n ≤ 2` results to higher order in ε
  (`n=1` to `ε^2`, `n=2` to `ε^1`), needed by `n=3` collinear subtraction. Gate:
  finite parts reproduce the reference exactly.

### Block N — n = 3 (all coupling tags together)
- **s10_amplitudes_n3** — trees 2→4, one-loop 2→3, two-loop 2→2, one-loop²
  2→2; spin- and photon-projected interferences. Gates: Ward identities, spin-sum
  reconstruction, Hermiticity; unpolarized two-loop matrix elements against
  published γ*→qq̄g results.
- **s11_vv** — reduce and evaluate the two-loop 2→2 integrals (one off-shell leg;
  masters known in the literature, recomputed by DE and checked by AMFlow);
  UV renormalization; γ5 finite renormalization. Gate: IR poles equal the
  Catani/Becher–Neubert two-loop prediction (tool-evaluated).
- **s12_rv** — one-loop × two cuts: reduction, masters (from Block R),
  endpoint distributions in `w`. Gate: master numerics vs AMFlow.
- **s13_rr** — tree × three cuts: same chain; distributions up to
  `[ln^3(w)/w]_+`. Gate: master numerics vs AMFlow.
- **s14_collinear_n3** — PDF and FF counterterms at order 3: spacelike/timelike
  splitting kernels (unpolarized, helicity, transversity, linear gluon) for QCD,
  QED and mixed QCD×QED; BMHV/Larin → MS̄ helicity conversion. Gate: kernels
  reproduce published moments; scheme check on `UU`.
- **s15_assemble_n3** — per channel and per `(a,b)`: VV + RV + RR + UV +
  collinear terms. Gate: every pole `ε^-4 … ε^-1` cancels for every spin,
  photon and charge component; finite export.
- **s16_final_fhats** — final symbolic F hats and native export in the
  reference schema, extended with the `(a,b)` tag.

### Block Q — lepton-side QED (n = 2, 3)
- **Q1** lepton-side kinematics, lepton PDF/FF factorization (MS̄).
- **Q2** lepton radiation and lepton–quark boson boxes at `n=2`.
- **Q3** the same at `n=3` (reusing Block N families where topologies match).
  Gate: QED pole cancellation with lepton collinear counterterms.

### Block V — validation and documentation (runs alongside)
- Abelian-limit and colour-factor checks between coupling tags.
- Spin-summed `UU` checks against available literature (e.g. NNLO numbers
  embedded in arXiv:2603.29673 / 2602.06364 for unpolarized SIDIS).
- Small-`q_T` limit at each order against the TMD-factorization prediction
  (logarithms of `q_T` fixed by known TMD ingredients).
- Notes updated after every stage (R15).

## 6. Acceptance gates (apply to every stage)

1. Exact reconstruction after every mapping or reduction.
2. Ward identity (photon and gluon) and Hermiticity of spin/photon matrices.
3. Spin-summed reconstruction equals the unpolarized result.
4. UV, soft and collinear poles cancel per component (never across channels).
5. Masters checked numerically to high precision at random physical points.
6. Native export reloads exactly; result hashes recorded.

## 7. Open decisions

| ID | Decision | Default / recommendation | Status |
|---|---|---|---|
| D1 | Exact meaning of the QED scope (R1) | All `α_s^a α_em^b`, `1 ≤ a+b ≤ 3`, exchanged photon not counted; hadronic + lepton side + lepton–quark boxes; photon-initiated (photon PDF) and photon-tagged routes included if the inventory produces them | Awaiting user confirmation |
| D2 | γ5 scheme at `n=3` | Larin scheme in FORM (standard in NNLO polarized SIDIS work, known MS̄ conversion), with a gate that reproduces the BMHV reference at `n ≤ 2` after conversion | Awaiting user confirmation |
| D3 | GitHub push access | Deploy key on Hoffman2 must be added to the repo with write access | Awaiting user action |
| D4 | Storage | Hoffman2 home has ~10 GB free of 60 GB; heavy caches on scratch (purge risk) and Git LFS for large results | Monitor |

## 8. Main risks

- **Master integrals for RR/RV at large `q_T`** (four scales: `Q^2`, `x̂`, `ẑ`,
  `w`). No public analytic results are known to us for this kinematics. Block R
  measures the difficulty first.
- **Size** of order-3 spin-projected traces (16 spin entries × 9 photon
  components × all coupling tags). Mitigation: FORM, early projection,
  per-diagram-pair processing, array jobs.
- **Lepton-side QED** adds variables and a different factorization. Kept in its
  own block so it cannot stall Block N.
- **Storage and scratch purge** on Hoffman2 (D4).

## 9. Lessons (self-improvement log)

- From the reference: a stage must not grow dozens of variant scripts; replace
  and keep history in git.
- From the reference: Wolfram `Put/Get` writes short symbol names; load the
  same packages before `Get` and assert rewrite counts.
- From the reference: contract photon projectors early and process diagram
  pairs separately; a global common denominator blows up.

## 10. Plan changes

| Date | Change | Reason |
|---|---|---|
| 2026-10-21 | v1 created | Initial setup |
