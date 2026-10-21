# common — shared stages

Stages used by several channels: reference import, toolchain, process inventory,
conventions, integral families, master integrals, collinear kernels.
See [../PLAN.md](../PLAN.md) Section 5 for the stage map.

## Stage ledger

| Stage | Contract | Result | Status |
|---|---|---|---|
| s01_import_reference | below | s01_result/ | running |
| s02_toolchain | below | s02_result/ (summary.json) | accepted 2026-10-21 |
| s03_process_inventory | below | s03_result/ | accepted 2026-10-21 |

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
