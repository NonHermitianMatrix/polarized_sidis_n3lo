# common — shared stages

Stages used by several channels: reference import, toolchain, process inventory,
conventions, integral families, master integrals, collinear kernels.
See [../PLAN.md](../PLAN.md) Section 5 for the stage map.

## Stage ledger

| Stage | Contract | Result | Status |
|---|---|---|---|
| s01_import_reference | below | s01_result/ | accepted 2026-10-21 |
| s02_toolchain | below | s02_result/ (summary.json) | accepted 2026-10-21 |
| s03_process_inventory | below | s03_result/ | accepted 2026-10-21 |
| s04_conventions | below | s04_result/ | accepted 2026-10-21 |
| s05_rr_rv_families | below | s05_result/ (masters.json) | accepted 2026-10-21 |
| s06_master_function_class | below | s06_result/ | running |

### s01_import_reference — pin and index the reference calculation
Coupling tags: (1,2), (2,2) [reference]. Scheme: BMHV (reference, read-only).
Inputs: github.com/NonHermitianMatrix/SIDIS_dsigma_till_NLO @ 4b61b3635f22ed62b51a89075c2873019c6ae421 (with LFS),
cloned to /u/scratch/r/rushil/polarized_sidis_n3lo_work/reference/SIDIS_dsigma_till_NLO.
Outputs: s01_result/manifest.json (path, sha256, size of every polarized_SIDIS file used later),
s01_result/reload.json (schema of each channel s15_result.wl). Method: python hashing; Mathematica + FeynCalc reload.
Gates: 1. HEAD equals the pinned commit; 2. no LFS pointer files left; 3. s15 result hashes equal those in
each s15_execution.json; 4. every s15_result.wl reloads with keys Fhats, NLOResponse, SpinLabels, PhotonLabels
and 9x4x4 NLO response dimensions. Resources: 1 slot, 8 GB, 1 h. Consumers: s04, s07.

### s02_toolchain — install and test the tools in project space
Inputs: pinned sources in .tools/src (sha256 in s02_result/sources.sha256): kira-3.1, qgraf-3.6.10, form-5.0.2,
Ferl7, FeynCalc 10.2.1, SubTropica 1.2.16 (+HyperFLINT), AMFlow 2.0, PolyLogTools e0284d0.
Outputs: .tools/{bin,form,Ferl7,wolfram_userbase}; s02_result/{check.log, *_test.log}.
Method: s02_toolchain.sh fetch (login) / build (compute); s02_toolchain_check.wls.
Gates: sources sha256; QGRAF generates tree and one-loop gamma* q -> q g diagrams; Kira reduces a bubble family;
FORM and FeynCalc agree exactly on a D-dimensional Dirac trace; SubTropica loads in Mathematica 13.1.
Resources: 4 slots, 4 GB/slot, 2 h. Consumers: all later stages.

### s03_process_inventory — QGRAF inventory of all processes and coupling terms (accepted 2026-10-21)
Process e(l) + i -> e(l') + F, i in {q, qbar, g, A}, |F| = 2..5, amplitudes up to 3 loops; vertex tags gs, ge, lep
(lep = photon vertices on the electron line: 1 = hadron side, >= 2 = lepton side). Terms pair amplitudes with equal
externals: a = (k1+k2)/2, b = (l1+l2)/2, a <= 3, b <= 3. Script s03_process_inventory.py (system python3),
QGRAF 3.6.10 (s02), job 15237492: 842 QGRAF runs, 285 non-empty amplitude classes, 574 terms, 7 s.
Gate: hadron-side (1,2),(2,2) channels contain the six reference channels -> PASS.
Channels (12): Hqq, Hqg, Hgq, Hgg, Hqqbar, Hqqprime (reference); new: Hqqbarprime (tagged distinct antiquark),
photon-initiated HAq, HAg, HAA, photon-tagged HqA, HgA.
Caveats: counts include diagrams/interferences that vanish by colour or Furry symmetry (removed by later tool runs);
for photon-initiated/-tagged channels b counts partonic couplings only (the photon PDF/FF is an input).
Outputs: amplitudes.json, terms.json (per term: a, b, initial, final, loops, side, ndiag, channels), channels.json,
checks.json, summary.md. Consumers: s04 (bases for new external states), s05, s07-s16, Block T, Block Q.

### s01_import_reference — result (accepted 2026-10-21, job 15237655)
Reference checkout: /u/scratch/r/rushil/polarized_sidis_n3lo_work/reference/ref_sparse (sparse: polarized_SIDIS only),
HEAD 4b61b363. LFS objects fetched by s01_lfs_fetch.py through the GitHub LFS batch API (git lfs pull hung on the
partial clone): 314 objects, 6.38 GB, each verified against its sha256 oid. Manifest: s01_result/manifest.json
(8965 files, sha256 + size). Gates: head_pinned, no_lfs_pointers, s15_hashes_match (200 published s15_result/ hashes
from the s15_execution.json records; 19 intermediate entries such as s15_scheme_result/ are listed in checks.json and
not gated, most are not published), reload_all (all six channels: keys present, NLOResponse 9x4x4) -> PASS.
Caveat for consumers: Get[] of the s15 results prints Power::infy (1/0) messages; locate the affected entries
(likely the separate t=-s boundary branch) before using them (s04/s07).

### s04_conventions — spin and photon bases in the Larin scheme (contract)
Inputs: reference polarized_SIDIS/common/s02_result/s02_result.wl (sha256 in s01_result/manifest.json).
Method: reuse the reference basis (U/X/Y/H Pauli insertions, quark/antiquark Dirac numerators, gluon Stokes tensors,
9 Hermitian photon components); promote numerators to D dimensions with FeynCalc ChangeDimension; Larin scheme via
FeynCalc FCSetDiracGammaScheme["Larin"]; real photons use the gluon polarization vectors; leptons use the U, H quark
numerators. Gates: reference basis loads (4 labels, 9 photon components); Larin active; for each of the 8 quark and
antiquark insertions the trace Tr[Gamma.gamma^mu.k.gamma^nu] in Larin equals the BMHV value at D = 4.
Output: s04_result/s04_result.wl, s04_result/checks.json. Run: qrsh, Mathematica 13.1, FeynCalc 10.2.1.
Consumers: s07 (Larin recomputation), s08-s10, Block Q.
Result (accepted 2026-10-21): all 10 gates pass; every quark and antiquark insertion (U, X, Y, H) gives the same
test traces in Larin and BMHV at D = 4 (two test strings, odd and even, so each insertion has a nonzero trace).

### s05_rr_rv_families — integral families for n = 3 real emission (contract)
Representative hadron-side (3,2) channel: gamma*(q) + q(p) -> q(k1) + X. RR: X in {ggg, Q Qbar g, q qbar g} at tree
level, unobserved momenta r1, r2, r3 = p + q - k1 - r1 - r2 (cut). RV: X in {gg, Q Qbar, q qbar} at one loop (loop l,
cut r1, r2 = p + q - k1 - r1). Massless photons and gluons share topologies, so the families also serve (2,3).
Step A: QGRAF 3.6.10 (s02) diagrams with propagator momenta. Step B: FeynCalc FCLoopFindTopologies and
FCLoopFindTopologyMappings on amplitude x conjugate denominator products (cuts included) -> minimal family set;
kinematics: p^2 = k1^2 = 0, q^2 = -Q2, s = (p+q)^2, t = (q-k1)^2, w = (p+q-k1)^2, solved by Mathematica.
Step C (after B): Kira 3.1 reduction of each top sector with cut propagators; record master counts.
Gates: every diagram pair maps onto a family (no unmapped products); family propagator sets complete (basis
completion); Kira finishes on each top sector. Outputs: s05_result/{diagrams_*.txt, families.m, summary.json}.
Result (accepted 2026-10-21). Step A: QGRAF diagrams RR 50/24/48 (ggg/QQg/qqg), RV 160/62/124 (one loop), trees 8/4/8.
Step B (job 15238221; FeynCalc 10.2.1 from ~/.Mathematica because of a qsub quoting bug, same version as the
project copy): kinematics solved by Mathematica (p.q = (Q2+s)/2, q.k1 = -(Q2+t)/2, p.k1 = (Q2+s+t-w)/2);
FCLoopFindTopologies -> partial fractions -> mappings -> subtopology mappings -> completion -> mappings:
RR 223, RV 191 complete 9-propagator families (families.m). Step C1 (s05_kira_inputs.wls): Kira configs via
FeynHelpers 2.0.0; top sector = the family's own denominators; cut lines = mcut-marked propagators.
171 families lack one or more cut lines among their denominators and vanish in reverse unitarity (kira_prepare.json).
Step C2 (s05_kira.sh/.py, s05_kira_task.sh; array 15240256, 8 x 4 cores): Kira 3.1 equation selection for the
remaining 159 RR + 84 RV families (r = denominators + 1, s = 1) -> master counts (masters.json):
RR 6784 summed over families (max 122 per family), RV 2683 (max 95); gate kira_all_reduced PASS.
Sums overcount masters shared between families; distinct masters are found in s06 (integral mappings).
Full symbolic reductions are deferred to s12/s13 (they need the actual numerators).

### s06_master_function_class — distinct masters and their function class (contract)
Step 1 (s06_distinct_masters.wls): read the Kira master lists of the 159 RR + 84 RV families (s05), convert to
GLI on the step-B families (cut lines kept marked by mcut so mappings preserve cuts) and identify equal
integrals across families with FeynCalc FCLoopFindIntegralMappings. Output: s06_result/distinct_masters.m,
counts. Gate: every master parsed; mapping run completes. Step 2 (after step 1): differential equations in
(s, t, w) at Q2 = 1 for a representative top family with Kira/LiteRed-type derivatives, canonical-form attempt
(Libra or INITIAL), alphabet. The plan is re-estimated after s06 (PLAN Block R).

s06 step 2b result (2026-10-22): differential equations for RR family rr129 (29 masters). Method: operators
O_ab = v_a.d/dv_b (v in p, q, k1) applied with FeynCalc FCLoopGLIDifferentiate (vector derivative + Contract);
loop-momentum numerators mapped back onto the family (FCLoopFromGLI -> FCLoopFindTopologies(PreferredTopologies)
-> FCLoopApplyTopologyMappings); 382 targets reduced by Kira 3.1 + FireFly onto the 29 masters (seeds r=10, s=2);
only mass-shell-preserving operator combinations used (null space of the p^2, k1^2 columns, 7 combinations, rank 4).
Gates (s06_de_points.wls, exact rational points): master list complete, Euler scaling, shell system consistent,
integrability (all pairs, 2 points) -> PASS. Candidate letters at Q2 = 1 (superset: denominator factors of the
reduction coefficients and of the solved system): s06_result/de_letters_points.txt (14 polynomials).
Discarded attempts recorded in kb/lessons.md: scalar-product derivatives, unsubstituted Pair kinematics,
shadowed loop variable t, off-shell operators.

s06 step 2c (2026-10-22): symbolic A_s, A_t, A_w for rr129 at Q2 = 1 (s06_de_points.wls DE_MODE=matrix, job 15243214):
s06_result/de_matrix.m; checks matrix_matches_points, matrix_integrability_points PASS; 13 letters
(de_letters_matrix.txt). Root letter -1+4st+2w-w^2 rationalized by RationalizeRoots aa31728 (s06_roots.wls,
RationalizeRoot[Sqrt[l]], gate root_rationalized PASS): s06_result/roots.m. Automatic Libra 54df72bcba84
epsilon-form attempt (s06_canonical.wls, job 15243224): change of variables passes the chain-rule gate, but no
variable has all denominators linear (Rookie not applicable) and the Kira master basis gives two denominators that
depend on ep and do not factor -> no automatic epsilon form. s06_result/canonical.m, canonical.log.
