# kb/channels.md — channel inventory

Final list from `common/s03_process_inventory` (accepted 2026-10-21): 12 channels. The reference
six plus Hqqbarprime, photon-initiated HAq, HAg, HAA and photon-tagged HqA, HgA. Per-channel
(a,b) and VV/RV/RR content: `common/s03_result/channels.json` on Hoffman2.

| Channel | Incoming → tagged | Reference content at `n ≤ 2` | New in this project | Caveats |
|---|---|---|---|---|
| Hqq | q → same-flavour q | Born, real, virtual; qgg, same- and distinct-flavour pair sectors | all `(a,b)`; Larin recompute | — |
| Hqg | q → g | Born, real, virtual | all `(a,b)`; Larin recompute | — |
| Hgq | g → fixed-flavour q | Born, real, virtual; dimensional gluon average | all `(a,b)`; Larin recompute | — |
| Hgg | g → g | real only at `n = 2` | all `(a,b)` | reference results live in `polarized_SIDIS/misc` |
| Hqqbar | q → same-flavour q̄ | real only at `n = 2` | all `(a,b)` | — |
| Hqqprime | q → distinct-flavour q | real only at `n = 2`; three charge-polynomial components | all `(a,b)` | — |
| Hqqbarprime | q → distinct-flavour q̄ | not separate in reference | from (1,3)/(2,2) on | computed explicitly; its relation to Hqqprime (charge conjugation of the tagged pair) to be established by a tool run, not assumed |
| HAq, HAg, HAA | photon (from proton) → q, g, γ | — | from (0,3) on | b counts partonic couplings; photon PDF is an input |
| HqA, HgA | q, g → tagged photon | — | from (0,3) on | photon FF is an input |
