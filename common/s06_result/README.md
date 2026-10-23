# s06_result — master integrals of the representative family rr129

"ffb" in a name = the improved (d-factorizing) master basis; no suffix = Kira's default basis.
Files marked (old) belong to superseded steps and are kept because the notes cite them.

| File | What it is | Made by |
|---|---|---|
| `distinct_masters.m`, `.json`, `step1.log` | Distinct masters over all families (RR 1626, RV 615). | s06_distinct_masters.wls |
| `alphabet.m`, `step2a.log` | SOFIA attempt (not applicable). | s06_alphabet.wls |
| `de_prepare.m`, `de_prepare.log` | Derivatives of the default-basis masters (old basis). | s06_de.wls prepare |
| `de_kira.log` | Kira reduction of those derivatives (old basis). | s06_de_kira.sh |
| `de_points.log`, `de_points_result.m`, `de_letters_points.txt` | Point checks of the DE and 14 candidate letters (old basis). | s06_de_points.wls |
| `de_matrix.m`, `de_matrix.log`, `de_letters_matrix.txt` | Symbolic A_s, A_t, A_w and 13 letters (old basis). | s06_de_points.wls DE_MODE=matrix |
| `de_assemble.log`, `de_assemble_attempt1.log` | (old) superseded assembly attempts. | s06_de.wls assemble |
| `roots.m`, `roots.log` | Rationalization of √P, P = (1−w)²−4st: new variables y1, y2, y3. | s06_roots.wls |
| `canonical.m`, `canonical.log` | (old) Libra attempt on the old basis. | s06_canonical.wls |
| `rr129_preferred_ffb.txt`, `ffb.log`, `ffb_attempt1.log`, `ffb_attempt2.log` | Improved 29-master basis; logs (two failed calls recorded). | s06_factorized_basis.wls |
| `de_prepare_ffb.*`, `de_kira_ffb.log` | Derivatives and their reduction in the improved basis. | s06_de.wls, s06_de_kira.sh (ffb) |
| **`de_matrix_ffb.m`**, `de_matrix_ffb.log`, `de_letters_matrix_ffb.txt` | **The DE matrices of rr129 used from here on** (all gates pass). | s06_de_points.wls (ffb, matrix) |
| `canonical_ffb.m`, `canonical_ffb*.log` | (old) Libra along s, 18/20 blocks (weak ε test). | s06_canonical.wls |
| `canonical_blocks_ffb.*` | (old) extra balances for two blocks. | s06_canonical_blocks.wls |
| `inspect_blocks_ffb.txt` | Printed matrices of the two hard blocks. | s06_inspect_blocks.wls |
| `eps_structure_ffb.txt`, `.m` | ε structure of every block, potentials of the ε⁰ diagonal. | s06_eps_structure.wls |
| **`eps0_ffb.m`**, `eps0_ffb.log` | **ε⁰ part removed for 15 sectors** (transformation T and new A). | s06_eps0_removal.wls |
| `inspect_2x2_ffb.txt` | Two-master sectors at ε = 0: matrices, eigenvalues, DSolve. | s06_inspect_2x2.wls |
| `blocks2x2_ffb*.log` | (old) Libra on the two-master sectors, variable by variable. | s06_2x2_blocks.wls |
| `inspect_2x2_steps_ffb.txt` | Matrices after each of those Libra steps. | s06_inspect_2x2_steps.wls |
| `canonica_ffb.log`, `canonica_diag/` | CANONICA attempt (stopped, no result). | s06_canonica*.wls |
| `blocks2x2_lee_ffb.*` | Two-master sectors by Lee's multivariate procedure. | s06_2x2_lee.wls |
| `assemble_ffb.m`, `assemble_ffb.txt`, `assemble_ffb.log` | Full transformation T and new A; printed ε⁰ couplings between sectors and the algebraic letters (a ± √P). | s06_assemble.wls |
| `eps_normalize_ffb.m`, `eps_normalize_ffb.log` | ε powers of the masters, constant ε transformation, and S with A = ε S. | s06_eps_normalize.wls |
| `invalid_eps0_transcendental_T/` | Logs of the first ε⁰-removal, assembly and normalization runs and of the inspection that found the artanh entries; their results were deleted (invalid, transcendental T). | — |
| `inspect_eps_ffb.*` | (in the folder above) entry-by-entry ε dependence of A/ε that revealed the error. | s06_inspect_eps.wls |
| `inspect_sector7_ffb.txt` | Sector 7 in RationalizeRoots' variables (complex letters). | s06_inspect_sector7.wls |
| `inspect_sector12_ffb.txt` | Sector-12 coupling block in (u,t,w): all factors are letters, poles up to cubic, ε-orders 1–4. | s06_inspect_sector12.wls |
| `offdiag2_ffb.log`, `offdiag2_progress_ffb.m` | Sector recursion log; saved state after the last finished sector (used to resume, R40). | s06_offdiag2.wls |
| `offdiag2_ffb.m` | CANONICA result: transformation and canonical matrices in (u,t,w) (eps symbol of CANONICA; load CANONICA first). | s06_offdiag2.wls |
| **`canonical_rr129_ffb.m`** | **Canonical DE of rr129**: S_u, S_t, S_w (dg = ep S g), 13 letters, change of variables, and the factors of T_total (g = T_total^-1 M). | s06_verify_canonical.wls |
| `verify_canonical_ffb.log` | End-to-end check: transformation chain, eps form, integrability — all PASS. | s06_verify_canonical.wls |
