# kb/stages.md — stage ledger (durable; live status is in progress.md)

Status values: `planned`, `contract` (contract written), `running`, `accepted`, `failed`,
`superseded`. Design of each stage: PLAN.md §5. Full contract and artifact ledger: the
owning README on Hoffman2.

| Stage | Block | Owner | Status | Result (Hoffman2 path) | Accepted | Consumers |
|---|---|---|---|---|---|---|
| s01_import_reference | F | common | accepted | common/s01_result/ (manifest.json, checks.json) | 2026-10-21 | s04, s07 |
| s02_toolchain | F | common | accepted | common/s02_result/summary.json | 2026-10-21 | all |
| s03_process_inventory | F | common | accepted | common/s03_result/ (terms.json, channels.json) | 2026-10-21 | s04–s16, Q |
| s04_conventions | F | common | accepted | common/s04_result/s04_result.wl | 2026-10-21 | s07–s16 |
| s05_rr_rv_families | R | common | accepted | common/s05_result/ (families.m, masters.json) | 2026-10-21 | s06, s12, s13 |
| s06_master_function_class | R | common | running: step 1 distinct masters, 2a SOFIA n/a, 2b DE rr129 PASS (6fa48a2); 2c symbolic A + roots PASS, automatic Libra ε-form not reached (37d03a6); waiting for method decision | common/s06_result/ | — | s12, s13 |
| s07_lower_orders_larin | L | channels | planned | — | — | s14, s15 |
| s08_direct_qed_lo | L | channels | planned | — | — | s09, s15 |
| s09_mixed_nlo | L | channels | planned | — | — | s14, s15 |
| s10_amplitudes_n3 | N | common/channels | planned | — | — | s11–s13 |
| s11_vv | N | channels | planned | — | — | s15 |
| s12_rv | N | channels | planned | — | — | s15 |
| s13_rr | N | channels | planned | — | — | s15 |
| s14_collinear_n3 | N | common/channels | planned | — | — | s15 |
| s15_assemble_n3 | N | channels | planned | — | — | s16 |
| s16_final_fhats_n3 | N | channels | planned | — | — | T, Q, V |
| s17_families_n4 | T | common | planned | — | — | s18–s21 |
| s18_amplitudes_n4 | T | common/channels | planned | — | — | s19 |
| s19_integrate_n4 | T | channels | planned | — | — | s21 |
| s20_collinear_n4 | T | common/channels | planned | — | — | s21 |
| s21_assemble_n4 | T | channels | planned | — | — | Q3, V |
| Q1–Q3 | Q | common/channels | planned | — | — | V |
