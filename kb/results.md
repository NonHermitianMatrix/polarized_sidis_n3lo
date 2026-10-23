# kb/results.md — key tool-produced numbers

Only values produced by a tool run in this project, or quoted from a cited source with the
source named (R7). Used for cost estimates and re-planning.

## From the reference (quoted from its README, not re-run)
- Unpolarized reference: real reduction 315 integrals → 8 cut masters; virtual 1625
  original targets → 252 canonical targets → 7 masters.

## This project
| Date | Stage | Quantity | Value | Source file |
|---|---|---|---|---|
| 2026-10-21 | s03 | QGRAF runs / non-empty amplitude classes / coupling terms | 842 / 285 / 574 | common/s03_result/checks.json |
| 2026-10-21 | s03 | terms per (a,b) hadron+lepton side | (1,2) 4; (0,3) 4+9; (2,2) 12; (1,3) 18+32; (3,2) 28; (2,3) 56+95; (3,3) 117+199 | common/s03_result/summary.md |
| 2026-10-21 | s01 | reference LFS objects fetched and sha256-verified | 314 objects, 6.38 GB; 8965 files | common/s01_result/checks.json |
| 2026-10-21 | s05 | (3,2) families RR / RV (complete, 9 propagators) | 223 / 191; with all cut lines 159 / 84 | common/s05_result/kira_families.json |
| 2026-10-21 | s05 | masters summed over families RR / RV (max per family) | 6784 (122) / 2683 (95); not yet deduplicated | common/s05_result/masters.json |
| 2026-10-21 | s05 | step B runtime (FeynCalc subtopology mapping, 1 kernel) | 2.7 h | common/s05_result/stepB.log |
| 2026-10-22 | s06 | distinct masters RR / RV | 1626 / 615 | common/s06_result/ |
| 2026-10-22 | s06 | rr129 DE: masters / derivative targets / shell-preserving combinations / candidate letters (Q2=1) | 29 / 382 / 7 (rank 4) / 14 | common/s06_result/de_points.log, de_letters_points.txt |
| 2026-10-22 | s06 | rr129 d-factorizing basis (findFactorizedBasis): masters / targets / A leaf count (old basis) / mixed ε-kinematic factors | 29 / 368 / 135522 (239334) / 0 | common/s06_result/de_matrix_ffb.log |
| 2026-10-22 | s06 | rr129 canonical DE: masters / letters / variables / CANONICA time / larger ansatz sectors | 29 / 13 (rational in u,t,w) / s=(1−u²−2w+w²)/(4t), √P=u / 94 min, 4 cores, 21 GB / {16,17} δN=1, {23,24} δN=2, {28,29} δN=2 | common/s06_result/canonical_rr129_ffb.m, offdiag2_ffb.log |
| 2026-10-22 | s06 | rr102PFR37C / rv104PFR46C canonical DE (default Kira basis): masters / letters / total time | 8 / 10 (no root) / 107 s; 8 / 14 (rational in s,t,u) / ~2 min | common/s06_result/fam/<fam>/canonical.m |
| 2026-10-23 | s06 | rr154 default basis (60 masters): Kira (full FireFly) / DE matrix / A leafcount / nonzero / letters / gates | 8331 s / 6171 s / 12981001 / 2120 / 31 / all PASS except eps_factorized_denominators | common/s06_result/fam/rr154/default_basis/ |
| 2026-10-23 | s06 | findFactorizedBasis time: rr129 (29) / rv126 (61) | 40 min / 5016 s | fam/rv126/run.log |
| 2026-10-23 | s06 | Kira mode A/B, rr154 DE targets (same inputs, 4 cores): full FireFly / sectorwise + firefly back | 8331 s / > 13400 s unfinished (0/10149 functions) → full FireFly kept | progress.md 2026-10-23 |
| 2026-10-23 | s06 | rr154 findFactorizedBasis: masters / time | 60 (basis_size PASS) / 6017 s | fam/rr154/ffb.log |
| 2026-10-23 | s06 | rv126 Kira, ffb basis, sectorwise + firefly back | 28813 s (default basis, full FireFly: 1094 s) | fam/rv126/run.log |
| 2026-10-23 | s06 | rv126 basis repair (s06_fix_basis, Smirnov–Smirnov): bad entries / replacements / letters / time | 408 → 0 / 1 (master 53: I_{1,1,0,0,1,0,1,1,2} → I_{1,1,0,0,1,-1,2,1,1}) / 32 / 471 s, 4.4 GB | fam/rv126/fixbasis.log |
