# common — shared stages

Stages used by several channels: import of the earlier calculation, tools, process inventory, conventions,
integral families, master integrals, differential equations. Everything here runs on the Hoffman2 cluster;
scripts write their results to `sNN_result/` (each has its own README listing its files).

**How to run a script.** Mathematica scripts (`.wls`) run as batch jobs with Mathematica 13.1:

    qsub -b y -cwd -N <name> -j y -o <log> -l h_data=<mem>,h_rt=<time> [-pe shared <n>] [-v VAR=value,...] \
         /u/local/apps/mathematica/13.1/Executables/math -script /u/home/r/rushil/polarized_sidis_n3lo/common/<script>.wls

Shell and Python scripts run the same way with `/bin/bash` or `/usr/bin/python3` as the program. Every script prints
`GATE <name> PASS|FAIL` lines for its checks and `ALLCHECKS PASS` when all pass; a result is accepted only then.

**Status words.** *final* = the script to use for that step; *superseded* = replaced by a better method (kept
because its output is cited in the notes); *diagnostic* = prints expressions to choose a method (rule R36);
*failed attempt* = did not give a result, reason given; *running* = current work.

## Scripts and the final pipeline

**Check before every submission (R38):** `SQ_FILE=<abs path> math -script common/s00_syntax_check.wls` — syntax of the whole file and any assignment to a protected (built-in) symbol.

**Before every commit:** `module load git/2.40.0; bash common/s00_lfs_sync.sh` — every file of 10 MB or more is put into Git LFS by its exact path (contents stored only on the GitLab mirror), and each folder holding such files gets a generated `LFS_FILES.md` (size, SHA-256, GitLab view/download links, how to fetch) that readers on GitHub see in place of the contents.

### s01 — import the earlier (n ≤ 2) calculation — accepted
| Script | Status | What it does |
|---|---|---|
| `s01_import_reference.sh` | final | Batch entry point: fetch the reference's large files, check hashes, write the manifest, reload results. |
| `s01_lfs_fetch.py` | final | Downloads the Git-LFS objects of `polarized_SIDIS/` through the GitHub LFS API and checks each sha256. |
| `s01_import_reference.py` | final | Gates 1–3 (pinned commit, no LFS pointers left, result hashes) and the file manifest. |
| `s01_reload.wls` | final | Gate 4: every channel's final result reloads in Mathematica with the documented 9×4×4 layout. |

### s02 — tools — accepted
| Script | Status | What it does |
|---|---|---|
| `s02_toolchain.sh` | final | `fetch` (login node) downloads pinned sources; `build` (compute node) builds and installs them in `.tools/`. |
| `s02_toolchain_check.wls` | final | Self-tests of every tool and a FORM-vs-FeynCalc trace cross-check. |

Pinned tools and checksums: `s02_result/sources.sha256` (Kira 3.1, QGRAF 3.6.10, FORM 5.0.2, Fermat, FeynCalc 10.2.1,
SubTropica 1.2.16, AMFlow 2.0, PolyLogTools, SOFIA, RationalizeRoots, Libra, findFactorizedBasis, CANONICA).

### s03 — inventory of all processes and coupling terms — accepted
| Script | Status | What it does |
|---|---|---|
| `s03_process_inventory.py` | final | QGRAF counts of every amplitude for e + parton → e + 2–5 partons/photons up to 3 loops; pairs them into cross-section terms α_s^a α_em^b (a ≤ 3, b ≤ 3, exchanged photon counted) and assigns channels. |

### s04 — spin and photon bases in the Larin scheme — accepted
| Script | Status | What it does |
|---|---|---|
| `s04_conventions.wls` | final | Builds the U/X/Y/H spin projectors and photon bases in the Larin scheme and checks them against the reference (BMHV) in 4 dimensions. |

### s05 — integral families of the (3,2) real emission — accepted
| Script | Status | What it does |
|---|---|---|
| `s05_diagrams.sh` | final | Step A: QGRAF diagrams with momenta for the double-real (RR) and real-virtual (RV) processes. |
| `s05_families.wls` | final | Step B: FeynCalc topologies → partial fractions → mappings → complete families (cut lines marked). |
| `s05_kira_inputs.wls` | final | Step C1: Kira configuration and job files for every family. |
| `s05_kira.py` | final | Steps C2/C3: `prepare` keeps families containing all cut lines (others vanish); `count` collects masters. |
| `s05_kira_task.sh` | final | Array task: reduces every 8th family with Kira (used for the production run). |
| `s05_kira.sh` | superseded | Single-job version of the reduction (replaced by the array tasks for faster scheduling). |

### s06 — master integrals: function class and canonical form — running
Representative family: **rr129** (double real, 29 masters). Steps in order, with the script to use:

| Step | Script | Status | What it does |
|---|---|---|---|
| 1 | `s06_distinct_masters.wls` | final | Distinct masters over all RR and RV families (FeynCalc integral mappings): RR 1626, RV 615. |
| 2a | `s06_alphabet.wls` | failed attempt | SOFIA letters from a Feynman graph; not applicable (families after partial fractioning are not graphs). |
| 2b | `s06_de.wls` with `DE_STEP=prepare` | final | Derivatives of the masters by the operators v_a·∂/∂v_b (FeynCalc), mapped back onto the family; Kira target list. |
| 2b | `s06_de_kira.sh` | final | Kira+FireFly reduction of the derivative targets onto the masters (`DE_BASIS=ffb` for the improved basis). Mode: `run_firefly: true` (default, full FireFly); `KIRA_FIREFLY=back` = sectorwise + back substitution only, measured slower on rr154 (> 13400 s unfinished vs 8331 s); `KIRA_DIR=<dir>` runs in a separate work directory (A/B timing tests). |
| 2b | `s06_de_points.wls` | final | Builds the matrices A_s, A_t, A_w (mass-shell operator combinations) and checks them at exact points (scaling, consistency, integrability); with `DE_MODE=matrix` builds them symbolically on parallel kernels. |
| 2b | `s06_de.wls` with `DE_STEP=assemble` | superseded | Old assembly (9-operator solve, off the mass shell); replaced by `s06_de_points.wls`. |
| 2c | `s06_roots.wls` | final | Finds letters that can give square roots (only P = (1−w)² − 4st) and rationalizes √P with RationalizeRoots. |
| 2d | `s06_factorized_basis.wls` | final | findFactorizedBasis + Kira: a master basis whose denominators factor into ε-part × kinematic part (`s06_result/rr129_preferred_ffb.txt`). |
| 2e | `s06_de.wls`, `s06_de_kira.sh`, `s06_de_points.wls` with `DE_BASIS=ffb` | final | The DE of rr129 in that basis → `s06_result/de_matrix_ffb.m` (all gates pass, no mixed ε-kinematic factors). |
| 2f | `s06_canonical.wls` | superseded | Libra balances along s only; 18 of 20 blocks, but Libra's `EFormQ` only tests linearity in ε. |
| 2g | `s06_inspect_blocks.wls` | diagnostic | Prints the matrices of the blocks Libra could not reduce. |
| 2g | `s06_eps_structure.wls` | diagnostic | ε structure of every block: which have triangular ε⁰ parts and their logarithmic potentials. |
| 2g | `s06_canonical_blocks.wls` | superseded | Extra balances for two blocks; replaced after the inspection. |
| 2h | `s06_eps0_removal.wls` | final (corrected) | ε⁰ removal (Magnus) for the 15 sectors with triangular ε⁰ part, in s, t, w at once; √P kept exact → `eps0_ffb.m`. Only algebraic entries of T are accepted (the first version accepted artanh entries in sector {7..11}; its results were discarded). |
| 2i | `s06_inspect_2x2.wls` | diagnostic | The five two-master sectors at ε = 0: matrices, eigenvalues, DSolve (one rational and one logarithmic solution each). |
| 2i | `s06_2x2_blocks.wls` | superseded | Libra balances along s, t, w in turn; balances along one variable add non-letter factors in the others. |
| 2i | `s06_inspect_2x2_steps.wls` | diagnostic | Replays those steps and prints the matrices after each (shows the non-letter factors 2t−w, 4+s, w−1). |
| 2j | `s06_canonica.wls` | failed attempt | CANONICA on the whole system in rationalized variables; stopped after 4.5 h without progress output. |
| 2j | `s06_canonica_diag.wls` | failed attempt | Per-sector CANONICA diagnostic; stopped together with the above. |
| 2k | `s06_2x2_lee.wls` | final | Two-master sectors by Lee's multivariate procedure: s first (Libra), then t, w with s-independent transformations from DSolve; strict test A at ε = 0 vanishes (all five pass). |
| 2l | `s06_assemble.wls` | final | Combines all sector transformations (block-diagonal T, inverted block by block) and applies them to the full system; checks every sector vanishes at ε = 0 and integrability; prints remaining letters and the ε⁰ couplings between sectors. |
| 2m | `s06_eps_normalize.wls` | superseded | Integer ε powers (vanishes at ε = 0) + FactorDependence; showed that constant transformations cannot finish (couplings into the two-master sectors have mixed ε dependence). |
| 2m | `s06_inspect_eps_orders.wls` | diagnostic | Exact order-1 ε normalization test and classification of the ε dependence of every entry. |
| 2n | `s06_offdiag.wls` | superseded | CANONICA RecursivelyTransformSectors on the whole system; re-derives every diagonal block (stalled on sector 7). |
| 2n | `s06_offdiag2.wls` | final | Rewrites the system in (u,t,w) with s = (1−u²−2w+w²)/(4t), so √P = u and all 13 letters are real; sector recursion with CANONICA's functions (CalculateNexta, TransformOffDiagonalBlock, TransformDlogToEpsForm), diagonal step only where CheckEpsForm fails (none in these variables); MAXSECTOR=k for a smoke test; per-sector timing and resumable progress. |
| 2n | `s06_inspect_sector7.wls` | diagnostic | Printed sector 7 in RationalizeRoots' variables: complex letters (P = −q² there) → reason for the u-variable. |
| 2n | `s06_inspect_sector12.wls` | diagnostic | Prints the coupling block of sector 12 exactly as CANONICA sees it (from the saved state after sector 11): denominators vs letters, pole orders, ε-orders, dlog test. |
| 2o | `s06_verify_canonical.wls` | final | End-to-end check of the whole chain at exact points: T_total⁻¹(A_u T_total − dT_total) = CANONICA result; ε-form; integrability. Writes `canonical_rr129_ffb.m`. |

### s06 for any family (generalized pipeline, 2026-10-22)

Run one family in ONE job (all steps, timed, resumable):

    qsub -b y -cwd -N s06fam -j y -o common/s06_result/fam/<family>/run.log -l h_data=6G,h_rt=24:00:00 -pe shared 8 \
         -v FAMILY=<family> /bin/bash /u/home/r/rushil/polarized_sidis_n3lo/common/s06_run_family.sh

| Script | Status | What it does |
|---|---|---|
| `s06_run_family.sh` | final | Runner (needed: the job shell is csh); DE route `DE_ROUTE=ratracer` (default: amplitudes -> s06_de_ratracer.sh -> reader) or `kira` (Kira + DE build); basis (Kira default first; mixed ε-kinematic denominators → `s06_fix_basis.wls`, findFactorizedBasis only if that fails) → derivatives → Kira → DE → ε⁰ removal → Lee → assemble → couplings → end-to-end check. Markers `.<step>.ok` make a rerun resume (R40). `FORCE_FFB=1`: basis search first — no longer recommended (decision D16: Kira default basis + `s06_fix_basis.wls` repair, 8 min for rv126 vs 84 min search). Kira runs with 8 threads, seeds capped at the targets’ dots and FireFly bunch size 2 (s06_de_kira.sh defaults). A fix to this script reaches only jobs submitted after it (a running bash keeps the old file). |
| `s06_family.wl` | final | Shared settings from FAMILY: kind, Kira directories, top sector (Kira's b-notation, leftmost digit = propagator 1), results folder `s06_result/fam/<family>/`. |
| `s06_de_ratracer.sh` | final (default DE route) | RatRacer (arXiv:2211.03572, `.tools/ratracer`): Kira only exports the IBP equations; RatRacer traces their elimination together with `master@k` (our basis) and `dv@j` (one equation per derivative, from `amplitudes_DE`), keeps only the DE entries `CO[dv@j, master@k]` and reconstructs them with FireFly. rv126: identical DE in 35 s instead of 8.6 h (Kira + DE build). `RT_MODE=targets`: reduces the DE targets instead and writes `results/<family>/kira_DETargets.m` for the basis repair. |
| `s06_de_ratracer_read.wls` | final | Reads `ratracer_A.txt` into `de_matrix.m` (d = 4 - 2ep); gates: basis = map masters, entries complete, eps-factorized denominators, integrability at regular exact points; `DE_REF=<file>` exact entry-by-entry check. |
| `s06_de_points.wls` `DE_MODE=amplitudes` | final | Writes the derivatives d/dv M_i = sum_t kap_v(i,t) target_t (`amplitudes_DE` + map `amplitudes_DE.m`) for the RatRacer route. |
| `s06_fix_basis.wls` | final | Repairs a basis whose DE has denominators mixing ε with the kinematics (Smirnov–Smirnov, arXiv:2002.08042): per sector, lowest level first, replaces a master by a same-sector DE target whose reduction coefficient carries the bad factor; A′ = U⁻¹(A U − ∂U) from the existing Kira reductions (no new Kira run). Keeps Kira’s DE as `de_matrix_kira.m`; writes `de_matrix.m` with `replacements` and `U`. Gates: no mixed factors, A U = ∂U + U A_kira at exact points, integrability. rv126: 1 replacement, 471 s. Called by the runner when only `eps_factorized_denominators` fails. |
| `s06_inspect_mixed.wls` | diagnostic | Where mixed ε-kinematic denominators sit: entries/masters/sectors of A, and the Kira targets whose reductions carry them (with r/s/dots). |
| `s06_eps0_removal.wls` | final | Square root first (one radicand linear in a variable → that variable from root = u²); then per sector, in an order making the ε⁰ part triangular (topological sort), letter normalizations and algebraic couplings; flags sectors whose log couplings cannot be fixed by ε powers. |
| `s06_2x2_lee.wls` | final | Lee's procedure for cyclic or flagged sectors (any size); sectors Libra cannot reduce (a letter quadratic and irreducible in every variable) are left to CANONICA. |
| `s06_offdiag2.wls` | final | ε powers (integer optimization), constant ε rescaling from FactorDependence on sampled matrices (gate: kinematics-free), CANONICA diagonal step where needed and couplings sector by sector. |
| `s06_inspect_block.wls` | diagnostic | Prints the ε⁰ matrices, eigenvalues, residues and DSolve of one sector (FAMILY, BLOCK=1_2). |

Verified families (end-to-end gate): rr129 (29 masters, 13 letters), rr102PFR37C (8, 10 letters, 107 s total),
rv104PFR46C (8, 14 letters, new root √((s+t)²+4w) → u).

Result: canonical DE of rr129 in `s06_result/canonical_rr129_ffb.m` (verified end to end). Still to do in s06: boundary values, solution in
Goncharov polylogarithms; then the plan re-estimate (end of Block R).

## Stage records (contracts and accepted results, chronological)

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

## s06 method R42 (2026-10-29): iterated-integral solution (PLAN §13) — FINAL scripts for these steps
- `s06_boundary_amflow.wls` — AMFlow 2.0 values of a family's Kira masters at one physical point (x^, z^, q_T^2 via
  AMF_X/AMF_Z/AMF_QT; AMF_PREC digits; AMF_EPSORDER n gives eps^(n-4) for two loop momenta; AMF_OUT file name). Keeps the
  masters only (AMFlow also returns auxiliary integrals). Output fam/<family>/boundary_amflow*.m.
- `s06_path_solve.wls` — solution along the straight path X0 → X1: B = T^-1(A T - dT) (T from TRI, default canonical.m),
  gates B0 strictly lower triangular and path regular, g(X0) from AMFlow, order-by-order block-triangular ODE solved by
  AMFlow's DESolver (not NDSolve), compared with independent AMFlow values at X1. Output fam/<family>/path_solution.m.
  rr102PFR37C: 34–39 digits agreement.
- `s06_sector_initial.wls` — SUPERSEDED for production by R42 (canonical forms optional): INITIAL/FiniteFlow canonical form
  per sector (seed from the adjoint eps^0 system; roots from half-integer residue eigenvalues; odd letters). Kept: the seed
  (horizontal-section) solver is reused for eps^0 triangularization. `.v1` = first version (trace-based roots).
- `s06_inspect_exponents.wls` — diagnostic: residue eigenvalues / diagonalizability of A0 per letter and at infinity.
- `s06_sector_eps0.wls` — FAILED attempt (eps^0 fundamental matrix; fails with log solutions), kept for the record.
- `s06_sector_de.sh` — now also CANON_METHOD=initial and a wider CANON_RETRY_DEFERRED (deferred|noRationalT|FAIL).
