# PLAN.md — what to compute, in which order

Living document (R17). Revised 2026-10-22 (v2). Changes are logged in §10.
How the agent works is in WORKFLOW.md; binding rules are in rules.md.

## 1. Target

Partonic hard coefficients ("F hats") of polarized SIDIS at large transverse momentum,
`e + N(spin) → e + h + X` with the tagged parton's spin kept, for every coupling order
`α_s^a α_em^b` with `1 ≤ a+b ≤ 3`; the exchanged photon's two powers of `α_em` are not
counted (R1). Each F hat is a 4×4 spin matrix (incoming U,X,Y,H × outgoing U,X,Y,H) for
each of 9 photon components (R2), written as exact distributions in `s23 = w`
(`δ(w)`, `[ln^k(w)/w]_+`, regular part) times symbolic functions (R3). γ5: Larin scheme,
consistent with the reference results (R28).

## 2. Order inventory

`n = a + b` is the order beyond the exchanged photon.

| n | (a,b) | Contents | Status |
|---|---|---|---|
| 1 | (1,0) | QCD LO: γ* a → b c | Reference (BMHV); recompute in Larin |
| 1 | (0,1) | Direct-QED LO: γ* q → q γ | New |
| 2 | (2,0) | QCD NLO | Reference (BMHV, finite part); recompute in Larin to higher ε order |
| 2 | (1,1), (0,2) | Mixed and pure QED at NLO, incl. lepton side × LO | New |
| 3 | (3,0) | QCD NNLO: VV, RV, RR | New, hardest |
| 3 | (2,1), (1,2), (0,3) | Mixed and pure QED at NNLO, hadronic and lepton side | New |

Photons and gluons are both massless vector bosons, so one set of integral families and
masters serves every `(a,b)` with the same topology; only couplings, colour/charge factors
and the absence of photon self-couplings differ. Diagrams are generated once with coupling
tags. Lepton-side QED breaks the "leptonic tensor × hadronic tensor" product and is handled
with collinear QED factorization (lepton PDFs/FFs in MS̄) and lepton–hadron hard
coefficients (Block Q).

## 3. Scheme strategy (R28)

- Everything new is computed in the Larin scheme.
- The `n ≤ 2` QCD pieces are recomputed in Larin (Block L), because the `n = 3` collinear
  and UV subtractions need them in the same scheme and to higher powers of ε than the
  reference stored.
- Gate L-G1: after conversion to the common final scheme, the recomputed `n ≤ 2` F hats
  equal the reference final F hats exactly, entry by entry. Only then may `n = 3` use them.
- Final F hats of all orders are exported in the reference's final scheme, so old and new
  results add consistently.

## 4. Tool chain (initial choice; may change per R5)

| Task | Primary tool | Cross-check / fallback |
|---|---|---|
| Diagram generation with coupling tags (gluon + photon, up to 2 loops) | QGRAF | FeynArts (diagram counts) |
| Dirac (Larin γ5), colour, spin-projector algebra | FORM | FeynCalc on small subsets |
| Integral family mapping, symmetries | Kira / LiteRed2 | exact reconstruction |
| IBP reduction | Kira + FireFly, Fermat | FIRE |
| Canonical differential equations | Libra / INITIAL / CANONICA | — |
| Boundary values, region expansion | asy (FIESTA), Mellin–Barnes | AMFlow |
| Analytic integration | SubTropica / HyperInt | — |
| Polylogarithms | PolyLogTools, HPL | GiNaC numerics |
| Numerical master checks | AMFlow | pySecDec / FIESTA |
| Splitting kernels, Larin→MS̄ conversion | published machine-readable files, checked by moments | — |
| Notes | tectonic 0.17.0 (sha256-pinned) | — |

All tools are installed in this project's own space on Hoffman2 (R29).

## 5. Stage map

Shared stages in `common/`, channel stages in channel folders (all on Hoffman2). Each stage
gets a contract (WORKFLOW.md §3) before coding.

### Block F — foundations
- **common/s01_import_reference** — clone the reference at the pinned commit on Hoffman2;
  import its conventions, spin/photon bases, Born tensors and final F hats with hashes.
  Gate: hashes match; native reload.
- **common/s02_toolchain** — install and test QGRAF, FORM, Kira, FireFly, Fermat,
  LiteRed2, Libra, PolyLogTools, AMFlow, SubTropica/HyperInt in project space.
  Gate: each tool's own test problem; versions and checksums recorded.
- **common/s03_process_inventory** — QGRAF lists all partonic processes and diagrams for
  every `(a,b)` with `n ≤ 3`; classify by incoming parton, tagged parton, charge structure
  (`e_q^2`, `e_q e_q'`, `Σe_q`, `n_f`…), photon-initiated or photon-tagged routes. Creates
  the final channel list and folders. Gate: the `n ≤ 2` QCD inventory reproduces the
  reference channels.
- **common/s04_conventions** — Larin-scheme spin projectors for U/X/Y/H and the photon
  basis, extended to real photons and leptons. Gate: spin-sum reconstruction,
  Hermiticity, projector normalization, 4-dimensional limit equals the reference basis.

### Block R — feasibility of the hardest integrals (front-loaded)
- **common/s05_rr_rv_families** — RR (tree, three cut propagators) and RV (one loop, two
  cuts) families with the tagged momentum fixed; Kira on the top sectors. Gate: complete
  reduction of a representative integrand; master counts recorded.
- **common/s06_master_function_class** — differential equations in the invariants
  (incl. `w`); canonical form; alphabet. Gate: canonical form with rationalized alphabet,
  or a recorded symbolic fallback. The plan is re-estimated after this stage.

### Block L — `n ≤ 2` in Larin, and the cheap new sectors
- **s07_lower_orders_larin** — recompute `(1,0)` and `(2,0)` per channel in Larin, real
  and virtual, kept to the ε order the `n = 3` subtractions need (`n=1` to `ε^2`,
  `n=2` to `ε^1`, to be confirmed by the s14 contract). Reuses the reference's integral
  families and masters, re-expanded deeper. Gate L-G1 (§3).
- **s08_direct_qed_lo** `(0,1)`. Gate: abelian limit of `(1,0)` under the colour→charge
  replacement where the diagram sets correspond.
- **s09_mixed_nlo** `(1,1)`, `(0,2)` hadronic side, Larin, to the ε depth `n = 3` needs.
  Gate: pole cancellation per component; abelian-limit checks against `(2,0)`.

### Block N — `n = 3` (all coupling tags together)
- **s10_amplitudes_n3** — trees 2→4, one-loop 2→3, two-loop 2→2, one-loop² 2→2;
  spin- and photon-projected interferences in Larin. Gates: Ward identities, spin-sum
  reconstruction, Hermiticity; unpolarized two-loop matrix elements vs published γ*→qq̄g.
- **s11_vv** — two-loop 2→2 reduction and masters (one off-shell leg; literature masters
  recomputed by DE, checked by AMFlow); UV renormalization; Larin finite renormalization.
  Gate: IR poles equal the Catani/Becher–Neubert two-loop prediction (tool-evaluated).
- **s12_rv** — one loop × two cuts; masters from Block R; endpoint distributions in `w`.
- **s13_rr** — tree × three cuts; distributions up to the `ln^k` power the tools produce.
- **s14_collinear_n3** — PDF/FF counterterms: spacelike and timelike kernels
  (unpolarized, helicity, transversity, linear gluon; QCD, QED, mixed) in the Larin form;
  Larin→final-scheme conversion. Gate: kernels reproduce published moments.
- **s15_assemble_n3** — per channel and `(a,b)`: VV + RV + RR + UV + collinear.
  Gate: all poles `ε^-4 … ε^-1` cancel for every spin, photon and charge component.
- **s16_final_fhats** — final symbolic F hats, reference schema plus the `(a,b)` tag,
  in the reference's final scheme.

### Block Q — lepton-side QED (`n = 2, 3`)
- **Q1** lepton-side kinematics; lepton PDF/FF factorization (MS̄).
- **Q2** lepton radiation and lepton–quark boson boxes at `n = 2`.
- **Q3** the same at `n = 3`, reusing Block N families where topologies match.
  Gate: QED pole cancellation with lepton collinear counterterms.

### Block V — validation and documentation (alongside all blocks)
- Abelian-limit and colour-factor checks between coupling tags.
- Numerical checks of `(3,0)` at finite `P_hT`: `UU` vs arXiv:2603.29673/2602.06364 and the
  helicity entry (incoming H, outgoing U) vs arXiv:2609.13743 (polarized, O(α_s^3), numerical).
- Small-`q_T` limit at each order vs the TMD-factorization prediction.
- Notes after every stage (R15).

## 6. Acceptance gates

Listed in WORKFLOW.md §5. Scheme gate L-G1 is in §3 above.

## 7. Decisions

Full Q&A log: kb/decisions.md. Summary:

| ID | Decision | Resolution |
|---|---|---|
| D1 | QED scope | All `α_s^a α_em^b`, `1 ≤ a+b ≤ 3`, exchanged photon not counted; hadronic + lepton side + boxes; photon-initiated/-tagged routes if produced (user, 2026-10-22) |
| D2 | γ5 scheme | Larin, consistent with the NLO reference (R28; user, 2026-10-22) |
| D3 | GitHub push access | Deploy key works (2026-10-22) |
| D4 | Storage | Home ~10 GB free of 60 GB; caches on scratch; Git LFS for large results. Monitor each stage |

## 8. Main risks

- **RR/RV masters at large `q_T`** (four scales: `Q^2`, `x̂`, `ẑ`, `w`); no public analytic
  results known to us. Block R measures the difficulty first.
- **Size** of `n = 3` spin-projected traces (16 spin entries × 9 photon components × all
  coupling tags). Mitigation: FORM, early projection, per-diagram-pair processing, arrays.
- **Larin recomputation of `n ≤ 2`** repeats the reference's work in a new scheme; the
  reference's integrals and masters are reused to keep it cheap.
- **Lepton-side QED** adds variables and a different factorization; kept in Block Q.
- **Storage** on Hoffman2 (D4).

## 9. Lessons

See kb/lessons.md. Stage status ledger: kb/stages.md.

## 10. Plan changes

| Date | Change | Reason |
|---|---|---|
| 2026-10-21 | v1 created | Initial setup |
| 2026-10-22 | v2: loop moved to WORKFLOW.md, lessons to lessons.md; §3 scheme strategy; Block L now recomputes `n ≤ 2` in Larin (s07) with gate L-G1; stages renumbered (s07–s09 in Block L); tools installed in project space | User chose Larin with NLO consistency (R28) and project isolation (R29) |
| 2026-10-22 | v2.1: decisions log and stage ledger moved to kb/ | Organized local knowledge base (R31) |
