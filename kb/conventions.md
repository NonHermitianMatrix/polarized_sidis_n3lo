# kb/conventions.md — conventions used by the calculation

Every entry cites its source. `[inherited, verify in sNN]` = read from the reference's
documentation, not yet checked by a tool run in this project.

## Order counting
- Cross-section terms `α_s^a α_em^b`; `b` **counts** the exchanged photon (Born exchange
  = `α_em^2`). Scope `a ≤ 3`, `b ≤ 3` (decisions.md D9).
- Difficulty level `n = a + b − 2` = couplings beyond the exchange (≈ loops + extra
  emissions): n=1 (1,2),(0,3); n=2 (2,2),(1,3); n=3 (3,2),(2,3); n=4 (3,3).
- Reference naming: "LO" = `O(α_s)`, "NLO" = `O(α_s^2)` at large `q_T`. (reference README)

## Channels and labels
- Channel `H_ab`: first label = incoming parton, second = tagged (observed, fragmenting)
  parton with momentum `k1`. (reference README) [inherited, verify in s03]

## Kinematics
- Unobserved momenta routed as `r` and `P_X - r` at `n = 2`, `P_X = p + q - k1`,
  `w = s23 = P_X^2`; cut measure `d^D r δ+(r^2) δ+((P_X - r)^2)`. (reference README,
  "Real emission: reverse unitarity") [inherited, verify in s07]
- Invariants in the reference result files: `Q^2, s, t, s23, D`; branch keys `t = sign·ω − s`
  with `ω > 0`, sign ∈ {1, −1}, and `0` for the `t = −s` boundary; select one branch, never
  sum. (reference polarized README) [inherited, verify in s01]

## Spin and photon bases
- Spin labels `U, X, Y, H`; F hat is 4×4 with **rows outgoing, columns incoming**.
  Quark X/Y = transverse-spin coherences; gluon X/Y = linear (Stokes) polarization.
  (reference polarized README) [inherited, verify in s01/s04]
- 9 photon components; F1/F2 are the legacy projections; full response `9×4×4`.
  (reference polarized README) [inherited, verify in s01]
- Reference quark insertions: `(r̸, γ5 s̸_X r̸, γ5 s̸_Y r̸, γ5 r̸)` for U,X,Y,H.
  (reference report l.131) [inherited; Larin form to be built in s04]

## γ5 scheme
- Reference: BMHV, finite helicity conversion to MS̄ applied in its S15 (Stratmann-sourced
  kernel). (reference report §S15)
- This project: Larin for all new work, no scheme mixing, gate L-G1. (rules R28, decisions D2)
- s04 (accepted 2026-10-21): Larin = FeynCalc `FCSetDiracGammaScheme["Larin"]` acting on the reference
  numerators promoted with `ChangeDimension[…, D]`; `$LeviCivitaSign` taken from the reference basis.
  All 8 quark/antiquark insertions give Larin = BMHV test traces at D = 4. Real photons use the gluon
  polarization vectors; leptons use the quark U and H numerators. File: `common/s04_result/s04_result.wl`.

## Result format (reference)
- Distribution keys `Delta, L0, L1, Regular` ↔ `δ(s23)`, `[1/s23]_+`,
  `[log(s23/B)/s23]_+`, regular; plus distributions subtract the test function's value at
  0 on `[0, B]`. Couplings and charges are already in the stored coefficients.
  (reference polarized README) [inherited, verify in s01]
- Load FeynCalc before reading native `.wl` results (colour-symbol contexts).
  (reference polarized README)
