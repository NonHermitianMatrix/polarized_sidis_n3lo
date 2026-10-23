# PLAN.md — what to compute, in which order

Living document (R17). Revised 2026-10-21 (v3). Changes are logged in §10.
How the agent works is in WORKFLOW.md; binding rules are in rules.md.

## 1. Target

Partonic hard coefficients ("F hats") of polarized SIDIS at large transverse momentum,
`e + N(spin) → e + h + X` with the tagged parton's spin kept, for every cross-section term
`α_s^a α_em^b` with `a ≤ 3` and `b ≤ 3`, where `b` includes the exchanged photon's `α_em^2`
(R1). Each F hat is a 4×4 spin matrix (incoming U,X,Y,H × outgoing U,X,Y,H) for each of 9
photon components (R2), written as exact distributions in `s23 = w` (`δ(w)`,
`[ln^k(w)/w]_+`, regular part) times symbolic functions (R3). γ5: Larin scheme, consistent
with the reference results (R28). All terms enter the final cross section.

## 2. Order inventory

`n = a + b − 2` = number of couplings beyond the exchanged photon; it sets the difficulty
(loops + extra emissions). (0,2) has no large-`q_T` term.

| n | (a,b) | Contents | Status |
|---|---|---|---|
| 1 | (1,2) | QCD LO: γ* a → b c | Reference (BMHV); recompute in Larin |
| 1 | (0,3) | Direct-QED LO: γ* q → q γ | New |
| 2 | (2,2) | QCD NLO | Reference (BMHV, finite part); recompute in Larin to higher ε order |
| 2 | (1,3) | Mixed QCD×QED NLO, hadronic side + lepton side × LO | New |
| 3 | (3,2) | QCD NNLO: VV, RV, RR | New, hard |
| 3 | (2,3) | Mixed QCD²×QED, hadronic and lepton side | New, hard (same integral families as (3,2)) |
| 4 | (3,3) | Mixed QCD³×QED: three-loop-type virtuals, up to four cut propagators | New, hardest (Block T) |

Photons and gluons are both massless vector bosons, so one set of integral families and
masters serves every `(a,b)` with the same `n` and topology; only couplings, colour/charge
factors and the absence of photon self-couplings differ. Diagrams are generated once with
coupling tags. The `n = 4` families of (3,3) are those of QCD at `α_s^4` without gluon
self-couplings on the photon line. Lepton-side QED breaks the "leptonic tensor × hadronic
tensor" product and is handled with collinear QED factorization (lepton PDFs/FFs in MS̄)
and lepton–hadron hard coefficients (Block Q).

## 3. Scheme strategy (R28)

- Everything new is computed in the Larin scheme.
- The `n ≤ 2` QCD pieces are recomputed in Larin (Block L), because the higher-`n`
  collinear and UV subtractions need them in the same scheme and to higher powers of ε
  than the reference stored.
- Gate L-G1: after conversion to the common final scheme, the recomputed `n ≤ 2` F hats
  equal the reference final F hats exactly, entry by entry. Only then may `n ≥ 3` use them.
- Final F hats of all orders are exported in the reference's final scheme, so old and new
  results add consistently.

## 4. Tool chain (initial choice; may change per R5)

| Task | Primary tool | Cross-check / fallback |
|---|---|---|
| Diagram generation with coupling tags (gluon + photon, up to 3 loops) | QGRAF | FeynArts (diagram counts) |
| Dirac (Larin γ5), colour, spin-projector algebra | FORM | FeynCalc on small subsets |
| Integral family mapping, symmetries | Kira / LiteRed2 | exact reconstruction |
| IBP reduction | Kira + FireFly, Fermat; for s12/s13 trial the user's ML seeding/settings method (github.com/NonHermitianMatrix/ML_for_Kira_Seeding_Reduction @ 3f9ada5) on a sample, adopt only if faster with identical coefficients | FIRE |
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
  every `(a,b)` in scope; classify by incoming parton, tagged parton, charge structure
  (`e_q^2`, `e_q e_q'`, `Σe_q`, `n_f`…), photon-initiated or photon-tagged routes. Creates
  the final channel list and folders. Gate: the (1,2), (2,2) inventory reproduces the
  reference channels.
- **common/s04_conventions** — Larin-scheme spin projectors for U/X/Y/H and the photon
  basis, extended to real photons and leptons. Gate: spin-sum reconstruction,
  Hermiticity, projector normalization, 4-dimensional limit equals the reference basis.

### Block R — feasibility of the hard integrals (front-loaded)
- **common/s05_rr_rv_families** — `n = 3` families: RR (tree, three cut propagators) and RV
  (one loop, two cuts) with the tagged momentum fixed; Kira on the top sectors. Gate:
  complete reduction of a representative integrand; master counts recorded.
- **common/s06_master_function_class** — differential equations in the invariants
  (incl. `w`); canonical form; alphabet. Gate: canonical form with rationalized alphabet,
  or a recorded symbolic fallback. The plan is re-estimated after this stage, including
  a first estimate for Block T.

### Block L — `n ≤ 2` in Larin, and the cheap new sectors
- **s07_lower_orders_larin** — recompute (1,2) and (2,2) per channel in Larin, real and
  virtual, kept to the ε order that the `n = 3` and `n = 4` subtractions need (fixed by
  the s14 and s20 contracts). Reuses the reference's integral families and masters,
  re-expanded deeper. Gate L-G1 (§3).
- **s08_direct_qed_lo** (0,3). Gate: abelian limit of (1,2) under the colour→charge
  replacement where the diagram sets correspond.
- **s09_mixed_nlo** (1,3), hadronic side, Larin, to the ε depth higher `n` needs.
  Gate: pole cancellation per component; abelian-limit checks against (2,2).

### Block N — `n = 3`: (3,2) and (2,3) together
- **s10_amplitudes_n3** — trees 2→4, one-loop 2→3, two-loop 2→2, one-loop² 2→2;
  spin- and photon-projected interferences in Larin, coupling-tagged. Gates: Ward
  identities, spin-sum reconstruction, Hermiticity; unpolarized two-loop matrix elements
  vs published γ*→qq̄g.
- **s11_vv** — two-loop 2→2 reduction and masters (one off-shell leg; literature masters
  recomputed by DE, checked by AMFlow); UV renormalization; Larin finite renormalization.
  Gate: IR poles equal the Catani/Becher–Neubert two-loop prediction (tool-evaluated).
- **s12_rv** — one loop × two cuts; masters from Block R; endpoint distributions in `w`.
- **s13_rr** — tree × three cuts; distributions up to the `ln^k` power the tools produce.
- **s14_collinear_n3** — PDF/FF counterterms: spacelike and timelike kernels
  (unpolarized, helicity, transversity, linear gluon; QCD and mixed QCD×QED) in the
  Larin form; Larin→final-scheme conversion. Gate: kernels reproduce published moments.
- **s15_assemble_n3** — per channel and `(a,b)`: VV + RV + RR + UV + collinear.
  Gate: all poles cancel for every spin, photon and charge component.
- **s16_final_fhats_n3** — final symbolic F hats for (3,2), (2,3) (and the lower orders),
  reference schema plus the `(a,b)` tag, in the reference's final scheme.

### Block T — `n = 4`: (3,3)
- **s17_families_n4** — feasibility first: integral families for three-loop 2→2 (VVV),
  two-loop × two cuts (RVV), one-loop × three cuts (RRV), tree × four cuts (RRR);
  reduction tests and function class. Gate: reductions complete on representative
  integrands; the plan for s18–s21 is fixed from the measured sizes.
- **s18_amplitudes_n4** — (3,3) amplitudes: three-loop 2→2, two-loop 2→3, one-loop 2→4,
  tree 2→5 interferences, coupling-tagged, spin/photon projected.
- **s19_integrate_n4** — VVV, RVV, RRV, RRR reductions, masters, endpoint distributions.
- **s20_collinear_n4** — counterterms with mixed `O(α_s^a α_em)` kernels up to three
  loops (source machine-readable kernels; otherwise derive by tool from colour-factor
  decomposed QCD kernels) and Larin conversion at this order.
- **s21_assemble_n4** — pole cancellation per component; final (3,3) F hats.

### Block Q — lepton-side QED (b = 3)
- **Q1** lepton-side kinematics; lepton PDF/FF factorization (MS̄).
- **Q2** lepton radiation and lepton–quark boson boxes with (1,3) and (2,3).
- **Q3** the same with (3,3), reusing Block T families where topologies match.
  Gate: QED pole cancellation with lepton collinear counterterms.

### Block V — validation and documentation (alongside all blocks)
- Abelian-limit and colour-factor checks between coupling tags.
- Numerical checks of (3,2) at finite `P_hT`: `UU` vs arXiv:2603.29673/2602.06364 and the
  helicity entry (incoming H, outgoing U) vs arXiv:2609.13743 (polarized, O(α_s^3),
  numerical).
- Small-`q_T` limit at each order vs the TMD-factorization prediction.
- Notes after every stage (R15).

## 6. Acceptance gates

Listed in WORKFLOW.md §5. Scheme gate L-G1 is in §3 above.

## 7. Decisions

Full Q&A log: kb/decisions.md. Summary:

| ID | Decision | Resolution |
|---|---|---|
| D2 | γ5 scheme | Larin, consistent with the NLO reference (R28) |
| D3 | GitHub push access | Deploy key works |
| D4 | Storage | Home ~10 GB free of 60 GB; caches on scratch; Git LFS for large results |
| D9 | Coupling scope (supersedes D1) | `a ≤ 3`, `b ≤ 3`, exchange counted in `b` (R1) |

## 8. Main risks

- **RR/RV masters at large `q_T`** (four scales: `Q^2`, `x̂`, `ẑ`, `w`); no public analytic
  results known to us. Block R measures the difficulty first.
- **(3,3) is an N3LO-type calculation** (three-loop virtuals, four-cut phase space, up to
  three-loop mixed collinear kernels, including timelike polarized ones). It is beyond
  published large-`q_T` work (arXiv:2609.13743 stops at (3,2), numerically). s17 decides
  its method and cost before any production work.
- **Size** of spin-projected traces (16 spin entries × 9 photon components × coupling
  tags). Mitigation: FORM, early projection, per-diagram-pair processing, arrays.
- **Larin recomputation of `n ≤ 2`** repeats the reference's work in a new scheme; the
  reference's integrals and masters are reused to keep it cheap.
- **Lepton-side QED** adds variables and a different factorization; kept in Block Q.
- **Storage** on Hoffman2 (D4).

## 9. Lessons

See kb/lessons.md. Stage status ledger: kb/stages.md.

## 11. Re-estimate after Block R (2026-10-22)

**Measured** (kb/results.md): (3,2) has 159 RR + 84 RV families with all cut lines; 6784 + 2683 masters summed over
families (max 122 / 95 per family), 1626 + 615 distinct. The representative family rr129 (29 masters) went through the
whole function-class pipeline (common/README.md, s06 steps 2b–2o) to verified canonical form, 13 rational letters,
in ≈ 2.5 h wall on 4 cores (≈ 10 core-hours): basis search ≈ 40 min, DE ≈ 10 min, sector transformations ≈ 10 min,
CANONICA couplings 94 min (largest sector 45 min).

**Not yet measured (so no total is quoted):** (i) scaling with the number of masters per family (CANONICA's ansatz
grows faster than linearly; families reach 122 masters); (ii) families with other square roots (rr129's root was
linear in s); (iii) boundary values and the polylogarithm solution; (iv) (3,3): only the term inventory (117 + 199
terms) exists, no family or master counts.

**Proposed next measurements** (cheap, before any production): run the same pipeline on two larger (3,2) families
(≈ 60 and the 122-master one) and on one RV family; count the (3,3) families and masters (QGRAF + FeynCalc + Kira
counting only, as in s05). Then fix the plan for Blocks N and T from those numbers.

## 10. Plan changes

| Date | Change | Reason |
|---|---|---|
| 2026-10-21 | v1 created | Initial setup |
| 2026-10-21 | v2: loop moved to WORKFLOW.md, lessons to lessons.md; §3 scheme strategy; Block L now recomputes `n ≤ 2` in Larin (s07) with gate L-G1; stages renumbered (s07–s09 in Block L); tools installed in project space | User chose Larin with NLO consistency (R28) and project isolation (R29) |
| 2026-10-21 | v2.1: decisions log and stage ledger moved to kb/ | Organized local knowledge base (R31) |
| 2026-10-21 | v3.1: ML Kira seeding method added as a candidate for s12/s13 (user request) | Faster reductions; validated per family class before adoption |
| 2026-10-21 | v3: counting with the exchange included; scope `a ≤ 3, b ≤ 3`; Block N covers (3,2), (2,3); pure-QED two/three-extra-photon terms removed; new Block T (s17–s21) for (3,3); Block Q follows b = 3 | User decision D9 |
| 2026-10-22 | §11 re-estimate after Block R: rr129 canonical form measured; scaling, other roots, boundary values and (3,3) counts still unmeasured | PLAN s06 contract |
