# Step 9: any point, polarized partons, azimuthal terms, Z and W

These are the scripts behind the commands that evaluate the result at a chosen point (s, t, s23) with s23 > 0. They keep their original names, because they call each other by name.

| Command (run in this order) | Result |
|---|---|
| `fhat.sh s t s23 [digits]` | master integrals at the point; unpolarized F1, F2 of qq, q qbar, qg, gq, gg |
| `fhat_pol.sh s t s23` | the same for polarized partons (transversity, helicity, linearly polarized gluons, T-odd) |
| `fhat_qo.sh s t s23` | q -> q' and q -> qbar' (another flavour) |
| `fhat_mu.sh s t s23` | dependence on muF and muR; helicity in the standard MSbar scheme |
| `fhat_sf.sh s t s23` | structure functions: cos(phi), cos(2 phi), polarized lepton |
| `fhat_sf.sh show s t s23 muF2 muR2 [sin2thetaW]` | photon, Z and W exchange |

s, t, s23 are fractions in units of Q^2, for example `fhat.sh 61/20 -13/25 3/10`.

**Before use:** run `tools/setup_workdir.sh` (see the main README) and work in the folder `detector_test/nnlo/` that it makes.

`run_commands.txt` lists the commands that were used. `FHAT_FILES.txt` is the list of result files and what they contain.

## How it works

1. The integrals of all families are known at the base point s = 3, t = -1/2, s23 = 1/3 (step 5). The script `y157_bdry.sh` and its predecessors compute them again with 100 digits, see below.
2. `fhat.sh` solves the differential equations from the base point to (s, t, s23), multiplies with the coefficients of the amplitude at that point, sums over the 113 families, adds the subtraction terms, checks that the poles in eps cancel, and writes F1 and F2.
3. The other commands use the same integrals with the coefficients of other spin states.

## Starting values with 100 digits

The scripts load the integrals at the base point from files with the tag `hz100`. They were made in five rounds. Each round removed a loss of digits found in the round before. `fams_all.txt` is the list of the 113 families.

| Round | Script | What it does | Tag |
|---|---|---|---|
| 1 | `y01_bdry.sh` (`y01b_bdry.sh`, `y01c_bdry_from.sh` for single families) | transport coefficients by series, polylogarithms with 100 digits | `hp100` |
| 2 | `y124c_bdry.sh`, `y124d_bdry.sh`, `y124e_bdry.sh` (`y124_bdry.sh`, `y124b_bdry.sh`: first attempts) | constants at s23 = 0 evaluated again from their exact expressions, 32 families | `hr100` |
| 3 | `y141q2_c4patch.wls`, `y142_bdry.sh` | exact constants of the regions with one soft and one hard loop, 5 families | `hx100` |
| 4 | `y147_j2rows.wls`, `y147_bdry.sh` | exact constants with two soft loops, 4 families | `hy100` |
| 5 | `y157_bdry.sh` (`y157b_bdry.sh` for F34, F37, F38, F77, F106) | matrices of the solution at full working precision, all families | `hz100` |

`y227_startvals.wls` writes these values as the files in `results/alpha_s3/starting_values/`, and `y228_tables.wls` writes the tables in `results/alpha_s3/tables/`.

## Limits

- The scripts read the output of steps 1 to 8 (traces, reductions, differential equations, starting values). These files are too large for this repo; the scripts of steps 1 to 8 make them.
- The chain has been run only on the cluster where it was written, not from this copy.
- Files that are named only in comments of other scripts are earlier versions, kept for reference.

## All files

| File | First comment line of the script |
|---|---|
| `b2can.m` |  |
| `fhat.sh` | fhat.sh <s> <t> <s23> [digits = 12]    F-hat_1, F-hat_2 at O(alphaS^3) (UU, s23 > 0), all five channels, at the point (rationals, |
| `fhat_hr100.sh` | fhat.sh <s> <t> <s23> [digits = 12]    F-hat_1, F-hat_2 at O(alphaS^3) (UU, s23 > 0), all five channels, at the point (rationals, |
| `fhat_hz100.sh` | fhat.sh <s> <t> <s23> [digits = 12]    F-hat_1, F-hat_2 at O(alphaS^3) (UU, s23 > 0), all five channels, at the point (rationals, |
| `fhat_mu.sh` | fhat_mu.sh <s> <t> <s23>                                  scale dependence of every finished block at the point (after fhat.sh, fhat_pol.sh, fhat_qo.sh); minutes; |
| `fhat_pol.sh` | fhat_pol.sh <s> <t> <s23> [ctdig = 38]   every polarized block of F-hat_1, F-hat_2 at O(alphaS^3) (s23 > 0) at the point (rationals, |
| `fhat_pol_tag.sh` | fhat_pol_tag.sh <s> <t> <s23> <btag> [jobs to wait for, colon list] (2026-12-26)   the polarized blocks of fhat_pol.sh again with the |
| `fhat_pol_tag0.sh` | fhat_pol_tag.sh <s> <t> <s23> <btag> [jobs to wait for, colon list] (2026-12-26)   the polarized blocks of fhat_pol.sh again with the |
| `fhat_pol_v1.sh` | fhat_pol.sh <s> <t> <s23> [ctdig = 38]   every polarized block of F-hat_1, F-hat_2 at O(alphaS^3) (s23 > 0) at the point (rationals, |
| `fhat_qo.sh` | fhat_qo.sh <s> <t> <s23>        F-hat_1, F-hat_2 of q -> q' and q -> qbar' (q' another flavour) at O(alphaS^3), s23 > 0, at the point |
| `fhat_sf.sh` | fhat_sf.sh <s> <t> <s23> [tag of the masters \| none]   all structure functions at a point: cos phi, cos 2 phi, polarized lepton, blocks for Z and W (after fhat.sh, fhat_pol.sh, fha |
| `fhat_x519i.sh` | fhat.sh <s> <t> <s23> [digits = 12]    F-hat_1, F-hat_2 at O(alphaS^3) (UU, s23 > 0), all five channels, at the point (rationals, |
| `gpl2.m` | gpl2.m (2026-12-06; notes item 168): eps-expansion of two-fold region integrals (two denominator linear forms), needs gpl_int.m. |
| `gpl3.m` | gpl3.m (2026-12-06; notes item 170): simplex integrals with ANY number of linear forms of integer powers (sunrise type with several trees); |
| `gpl3b.m` | gpl3b.m = gpl3.m + forms with one zero coefficient (all at the same index i1, put on the outer variable: c.z = (1-uu) l(x), |
| `gpl3c.m` | gpl3c.m (2026-12-06; notes item 170) = gpl3b.m with outer endpoint powers of any sign.  Needs gpl_intc.m (exact intT at singular endpoints, |
| `gpl_int.m` | gpl_int.m (2026-12-06; step 4 production, notes items 74(b), 167(i)): eps-expansion of one-fold region integrals |
| `gpl_intb.m` | gpl_intb.m (2026-12-06; notes item 170) = gpl_int.m with exact eulerSeries for endpoint powers a <= -2 or b <= -2. |
| `gpl_intc.m` | gpl_intc.m = gpl_intb.m + intT fixed at the source (boundary finite part, below); eulerSeries by parts kept (then only k = 1 poles at 0, 1). |
| `map84b.sh` | map84b.sh <rawdir> <n> <K> (2026-12-23): x84b on the diagrams i, i+K, i+2K, .. of 1..n (i = array task id); finished diagrams are skipped. |
| `run_kinput.sh` |  |
| `sigH.m` | sigH.m (2026-12-23, notes 245(i), class 3): signs of the helicity blocks HH computed with the raw insertion, read off at O(alphaS^2) |
| `tag1.m` |  |
| `tag2.m` |  |
| `wkenv.sh` | wkenv.sh (2026-12-23): source this in the shell that calls sbatch.  The exported function goes into the job environment and makes every |
| `x107_masters.wls` | x107_masters: the masters of the eps-form subsystem of each family, one line "fam i a1,..,a9" (input of x107_regions.py) |
| `x107_regions.py` | x107_regions (2026-12-06, items 165, 167(h)): eps-parts of the threshold regions of the sector of EVERY master of the eps-form |
| `x107b_regions.py` | x107b_regions = x107_regions with paths: usage python -I x107b_regions.py <ncpu> <masters file> <regions file>. |
| `x109_regionLP.m` | x109_regionLP (2026-12-06, items 60, 68, 74(b), 165): leading threshold coefficients of masters from momentum regions, automatic. |
| `x109b_regionLP.m` | x109_regionLP (2026-12-06, items 60, 68, 74(b), 165): leading threshold coefficients of masters from momentum regions, automatic. |
| `x110_bdry_reg.wls` | x110_bdry_reg (2026-12-06; step 4 production, notes items 57, 74(b), 165, 167(h,i)): threshold constants c of the discontinuity |
| `x110_regspec.m` | x110_regspec (2026-12-06; step 4 production, notes items 74(b), 167(i)): EXACT region data of a master at s23 -> 0, as |
| `x110b_bdry_reg.wls` | x110b_bdry_reg (2026-12-06; step 4 production, notes items 57, 74(b), 165, 167(h,i), 168): threshold constants c, exact, order by order in eps. |
| `x110b_regspec.m` | x110b_regspec (2026-12-06; step 4 production, notes items 74(b), 167(i), 168): EXACT region data of a master at s23 -> 0. |
| `x110c_regspec.m` | x110c_regspec (2026-12-06; notes item 168): as x110b_regspec.m, plus dotted cut lines in the sunrise type. Nested bubbles: a bubble (a1, a2) |
| `x110d_regspec.m` | x110d_regspec (2026-12-06; notes item 168): as x110c plus class -1 with a hard triangle (triSpec). |
| `x110e_regspec.m` | x110e_regspec (2026-12-06; notes item 168): as x110d plus two denominator linear forms (twoForm, gpl2.m). |
| `x110g_regspec.m` | x110g_regspec = x110e_regspec with one-fold rhs expanded to K - ord(prefactor) only. |
| `x110i_regspec.m` | x110i_regspec = x110g_regspec with monomial forms absorbed (oneForm) and edge poles refused in twoForm. |
| `x110k_regspec.m` | x110k_regspec = x110i_regspec + several denominator trees (multiSpec, gpl3.m; mfTwo = True also routes two trees there). |
| `x110l_regspec.m` | x110l_regspec = x110k_regspec with two or more trees by the direct simplex integration (gpl3b.m) by default; twoForm only with |
| `x110m_regspec.m` | x110m_regspec = x110l_regspec + forms vanishing at different vertices by partial fractions (pfZeros); load after gpl_intb.m |
| `x110p_regspec.m` | x110p_regspec = x110m_regspec with several forms at any endpoint powers (gpl3c.m: outer Hermite subtraction; orders -4..K). |
| `x110q_regspec.m` | x110q_regspec = x110p_regspec + class -1 with a hard three-mass triangle of type T_A/T_B, dots allowed (tri3Spec, term kind "t3": x124_tri3.m; notes item 187). |
| `x111_box1.m` | x111_box1 (2026-12-07, notes item 175).  Class -1 with a hard BOX whose legs depend on the collinear fraction x (X-bubble pair, lines |
| `x111_box1b.m` | x111_box1 (2026-12-07, notes item 175).  Class -1 with a hard BOX whose legs depend on the collinear fraction x (X-bubble pair, lines |
| `x111_eikrec.py` | x111_eikrec (2026-12-06, notes item 171): recipes of the eikonal threshold regions (lambda = -3, -4) of the masters. |
| `x111_eikspec.m` | x111_eikspec (2026-12-06, notes item 171): exact eps-dependence of the eikonal threshold regions lambda = -3, -4 from the recipes of |
| `x111_eikspec2.m` | x111_eikspec2 = x111_eikspec + type N2 (notes item 175, x111d_eikrec.py).  Soft theta: loop momenta u, w, n = u + w, |
| `x111_factspec.m` | x111_factspec (2026-12-07, notes item 174).  Load after x110p_regspec.m and x111_pairspec.m. |
| `x111_pairs.py` | x111_pairs (2026-12-07, notes item 174): masters with several X-bubble pairs -> the pairs that are lambda=-1 facets at the census minimum |
| `x111_pairspec.m` | x111_pairspec (2026-12-07, notes item 174): regionSpecs of x110p_regspec.m with several X-bubble pairs: only the pairs that are |
| `x111_pairspec2.m` | x111_pairspec2 = x111_pairspec + class -1 with a hard box (boxClass1, x111_box1.m; notes item 175). |
| `x111b_eikrec.py` | x111b_eikrec (2026-12-07, notes item 171): recipes of the eikonal threshold regions (lambda = -3, -4), general routing. |
| `x111d_eikrec.py` | x111d_eikrec = x111c + lambda = -4 type N2 (notes item 175): three soft quadratics m1, m2, m3 = q1 m1 + q2 m2 (a two-loop theta), |
| `x111h_eikrec.py` | x111h_eikrec (2026-12-08, notes item 200) = x111g + lambda = -4 type N4 (soft kite): soft momenta l1, l2, K = l1 + l2; quadratic on K |
| `x111i_eikrec.py` | x111i_eikrec (2026-12-14, notes item 241) = x111h + lambda = -4 type N5 (soft kite with side content): soft u, K (both quadratic, unit), |
| `x112_kite.m` | x112_kite.m (2026-12-07; notes item 176): F42 m43, class -2 region with both loops collinear to X: the massless kite |
| `x124_tri3.m` | x124_tri3.m (2026-12-08; notes item 187): class -1 regions whose hard part is the massless triangle with three off-shell legs of type |
| `x126_box2mh.m` | x126_box2mh.m (2026-12-08; notes item 188): class -1 regions whose hard part is the massless box with two adjacent light-like legs |
| `x127_eikin.m` | x127_eikin.m (2026-12-08; notes item 189): eikonal S1g recipes (lambda = -3) whose collinear fraction z sees a denominator tree with |
| `x128_nest2.m` | x128_nest2.m (2026-12-08; notes item 189): class -2 nested regions with two (or more) denominator trees.  As the one-tree case with |
| `x134_nestnum.m` | x134_nestnum.m (2026-12-08; notes item 190): class -2 three-particle cut whose collinear line (momentum q_i + q_j of two cut lines, C = 0 or +-cX) |
| `x139_box2me.m` | x139_box2me.m (2026-12-08, notes item 191(b)) = x137_box2me.m + invariants of fixed NEGATIVE sign on (0,1) (time-like) and arguments |
| `x141_nestdot.m` | x141_nestdot.m (2026-12-08, notes item 191(c)): nested three-particle cut with general indices of the cut lines (dots) and of the collinear line. |
| `x146_hbox.m` | x146_hbox.m (2026-12-08, notes item 192): the massless two-mass-hard box at ONE point, all orders in eps, from its canonical DE. |
| `x148_ombox.m` | x147_ombox.m (2026-12-08, notes item 192): massless ONE-mass box at one point, all orders in eps.  Hard part of the soft x hard region |
| `x149_kitetrees.py` | x149_kitetrees (notes item 193): kite masters (allch_e_local/kites_g.txt, \|Z\| = 5): orientation a, b with a, a - X \| b, b - X \| a - b the five |
| `x149_trips.py` | x149_trips (2026-12-08, notes item 193): from allch_e_local/kites_g.txt (x149_kitecensus): per master with >= 2 three-particle X-cuts, |
| `x150_kite.m` | x150_kite.m (2026-12-08, notes item 193): one kite row per kite family.  The kite master whose trees are c1 (1 - z) on one leg and |
| `x158_fastrhs.m` | x158_fastrhs.m (2026-12-08): specRhsF of x110q with the eps-series assembled order by order.  Same result, same term types. |
| `x163_b2fix.m` | x163_b2fix.m (2026-12-08, notes item 197): the bubble words and endpoint jets of x126 used b2cL[c]^k/k! with k = 0; for a mass equal to 1 |
| `x164b_kitegen.m` | x164b_kitegen.m = x164_kitegen.m with the kgDec precedence fix (2026-12-08, notes item 198): kite region rows of item 193 for every kite master (any linear trees, numerators). |
| `x165_pairspec10.m` | x165_pairspec10.m (2026-12-08, notes item 199) = x149_pairspec8.m + class -1 hard parts with lines on the X ray (raySpec, x165_rayspec.m). |
| `x165_pairspec11.m` | x165_pairspec11.m (2026-12-17) = x165_pairspec10.m + shiftRay (translated hard loop for the ray test), see below. |
| `x165b_rayspec.m` | x165_rayspec.m (2026-12-08, notes item 199): class -1 regions whose hard part has three lines on the X ray (kite masters at lambda = -1). |
| `x165c_rayspec.m` | x165c_rayspec.m (2026-12-15, notes item 244(u)) = x165b with the sign of the constant offsets fixed.  The hard lines are |
| `x166_eikspec3.m` | x166_eikspec3.m (2026-12-08, notes item 200) = x111_eikspec2 (loaded before) + lambda = -4 type N4, the soft kite (x111h_eikrec.py). |
| `x166_j2.wls` | x166_j2.wls (2026-12-08, notes item 200): eps-expansion of the soft-kite function of type N4 (aq = {1,1}), |
| `x166y22_bdry_reg.wls` | x166y22_bdry_reg = x166y21 + x330_box1inv.m (box1 rows with G vanishing at an endpoint: inverted four-corner form, notes item 244(ac)). |
| `x167b_b2fast.m` | x167b_b2fast.m = x167 with the replacement applied to the named functions. x167_b2fast.m (2026-12-08, notes item 203(b)): word coefficients of the triangle and box words (t3f3, t3u |
| `x168_der_var.wls` | x168_der_var (2026-12-09, notes item 206) = x90_der_family with the variable of differentiation as second argument (s23, t or s): |
| `x174_keyval.wls` | x174_keyval.wls (2026-12-12, notes items 216(f), 218): region integrals by type key, without a frame. |
| `x176_fill.wls` | x176_fill.wls (2026-12-12, notes item 218): the region constants of the pivot masters of one family, each distinct integral once. |
| `x176b_fill.wls` | x176b_fill.wls (2026-12-12, notes items 218, 219) = x176_fill.wls for ALL masters with census data (list keyval/all_<fam>.txt), one file per |
| `x176d_fill.wls` | x176d_fill.wls (2026-12-12, notes item 221) = x176b_fill.wls with a time limit per spec (argument 5, seconds): a spec that exceeds it leaves |
| `x178b_holo.m` | x178b_holo.m (2026-12-12, notes item 222): the hard-loop integrals of class -1 as matrix elements of ONE transport matrix. |
| `x179_fill.wls` | x179_fill.wls (2026-12-12, notes item 222) = x176d_fill.wls with the triangle and two-mass-hard box term integrals (keys u, v, b2U_id, b2V_id) |
| `x179_holo.m` | x179_holo.m (= x178b_holo.m with linear-time accumulation in hoJ and Expand in place of Together on the word coefficients; 2026-12-12, notes item 222): the hard-loop integrals of c |
| `x179b_fill.wls` | x179b_fill.wls (loads x179b_holo.m) = x179_fill.wls (2026-12-12, notes item 222) = x176d_fill.wls with the triangle and two-mass-hard box term integrals (keys u, v, b2U_id, b2V_id) |
| `x179b_holo.m` | x179b_holo.m (= x179_holo.m without MatrixPower; x179_holo.m = x178b_holo.m with linear-time accumulation in hoJ and Expand in place of Together on the word coefficients; 2026-12-1 |
| `x179c_fill.wls` | x179c_fill.wls (loads x179c_holo.m) = x179b_fill.wls (loads x179b_holo.m) = x179_fill.wls (2026-12-12, notes item 222) = x176d_fill.wls with the triangle and two-mass-hard box term |
| `x179c_holo.m` | x179c_holo.m (= x179b_holo.m with Psi(0) through eps^(K+1) instead of K+2 and a disk cache of the box constant U(0), key = box line and order: its cost grows ~75x per order, measur |
| `x186_holo.m` | x186_holo.m (2026-12-13, notes item 226) = x179c_holo.m with (i) the closed form of the box value U(0) (one-mass box, all orders) in place of the library recursion and its disk cac |
| `x186b_holo.m` | x186b_holo.m (2026-12-13, notes item 226; = x186_holo.m with hoPsiMax) = x179c_holo.m with (i) the closed form of the box value U(0) (one-mass box, all orders) in place of the libr |
| `x186c_holo.m` | x186c_holo.m (2026-12-13, notes item 226; = x186b_holo.m with a non-recursive library check of U(0): in x186b the check called the library, whose words call b2U0, which called the  |
| `x187_hjnum.m` | x187_hjnum.m (2026-12-13, notes item 226): numerical values of the transport coefficients HJ of x186_holo.m. |
| `x187c_hjnum.m` | x187c_hjnum.m (= x187_hjnum.m with local solver variables; Psi(0) evaluated by hjVal (it contains G1 words for the v chain); precision 20 digits as in the driver) (2026-12-13, note |
| `x188_fillc.wls` | x188_fillc.wls (2026-12-13, notes item 226): the hard class -1 constants (three-mass triangle, two-mass-hard box) in the COMPACT form: |
| `x188_hjnum.wls` | x188_hjnum.wls (2026-12-13, notes item 226): numerical values of all transport coefficients that the compact store keyval/vc uses. |
| `x200_transport.wls` | x200_transport (2026-12-14, notes item 238): step 5, the transport of item 231(e) for a family with a general frame. |
| `x200f_transport.wls` | x200f_transport (2026-12-14, notes item 242(t)) = x200e with gEvalC (contour of gplNumHP; letters in (0,1) allowed). |
| `x200gch2_transport.wls` | x200gch2 (2026-12-19, notes 245(i)) = x200gch with option pgall: every word of c with stored precision below pg is re-evaluated (x200h kept |
| `x200j_transport.wls` | x200j_transport (2026-12-14, notes item 242(af)) = x200i with $MaxExtraPrecision = 60 for the substitution into c.  c carries exact |
| `x200z_transport.wls` | x200z_transport (2026-12-23) = x200gch2_transport with option cq=<file in Kfam> for the step-4 file (see the comment at cqFile). |
| `x200zx_transport.wls` | x200zx_transport (2026-12-24) = x200zv_transport without any Series call on numbers (see the comment at pBg); with noomega the |
| `x207_eikspec4.m` | x207_eikspec4.m (2026-12-14, notes item 241) = x166_eikspec3 (loaded before) + lambda = -4 type N5, the soft kite with side content |
| `x213_kernels.m` | x213_kernels.m (2026-12-14, notes item 242(c)): splitting kernels per flavour in the world of one tagged flavour u, |
| `x213g_kernels.m` | x213g_kernels.m (2026-12-19, notes 245(h)): x213_kernels.m plus the NLO kernels of the gluon channels, regular parts at x < 1, a_s = alpha_s/(4 pi). |
| `x216_cuts.m` | x216_cuts.m (2026-12-14, notes item 242(h)): s23-cuts of the one-loop masters with the corner pair {0, P}, as lists of the |
| `x217_mpl.m` | x217_mpl.m (2026-12-14, notes item 242(k)): exact cut library in multiple polylogarithms. |
| `x217_mpl2.m` | x217_mpl3.m (2026-12-23) = x217_mpl2.m with the matching point of gEval kept inside (0, 1): see the comment at rho. |
| `x217_mpl3.m` | x217_mpl3.m (2026-12-23) = x217_mpl2.m with the matching point of gEval kept inside (0, 1): see the comment at rho. |
| `x220_ctline.wls` | x220_ctline (2026-12-14, notes item 242(o)): one line convolution of omega_2 for the full-colour counterterm, in closed form. |
| `x221_ct1exact.wls` | x221_ct1exact (2026-12-14, notes item 242(o)): the omega_1 part of the full-colour counterterm of qq and qqbar at (3, -1/2, 1/3), |
| `x221_int.m` | x221_int.m (2026-12-14): the word integrator of x220_ctline.wls as a library (variable xx, end point Yx passed explicitly): |
| `x244_box1c.m` | x244_box1c.m (2026-12-14, notes item 242(ad)): class -1 rows with a hard two-mass-easy box (x111_box1b: two "2fe" terms) in closed form. |
| `x244b_box1c.m` | x244b_box1c.m = x244_box1c.m + identically vanishing corners dropped (F(0) = 0 in dimensional regularisation: the l0 = 0 branch of boxClass1). |
| `x244c_box1c.m` | x244c_box1c.m = x244b + corners vanishing at an endpoint as exact twists (corner groups, each with its eps^-1 term), endpoint |
| `x244d_box1c.m` | x244d_box1c.m = x244c + corners vanishing at u = 1 mirrored to y = 1 - u (their group has its own twist and rational factor), |
| `x244e_box1c.m` | x244e_box1c.m = x244d + the word integrals of each corner group in parallel (one ParallelMap over the distinct words), with stamps. |
| `x252_hjw.wls` | x252_hjw (2026-12-14, notes item 243(b)): the transport coefficients HJ of x186c_holo.m in closed form.  For the chain and twist of |
| `x257_hjfix.wls` | x257_hjfix (2026-12-14, notes item 244(g)): HJ values of the factored step-4 files that hjNum returned without digits (accuracy < 25: |
| `x257e_hs.wls` | x257e_hs (2026-12-23, notes 245(i)) = x257d_hs with the gate against the stored hjNum values as option gate=<number> (default 10^-12) |
| `x470_assemble.wls` | x470_assemble (2026-12-21, notes item 245(i), form of item 243(e3)): the O(alphaS^3) hats at (s1, t1), s23 = 1/3, from |
| `x471b_K1gg.wls` | x471b (2026-12-22, notes 245(i)): copy of the cluster script x212k_K1gg.wls run at any point: odir = $CTDIR (per-point directory with links to the point-independent inputs), {sv, t |
| `x471b_ct1g.wls` | x471b (2026-12-22, notes 245(i)): copy of the cluster script x221g_ct1.wls run at any point: odir = $CTDIR (per-point directory with links to the point-independent inputs), {sv, tv |
| `x471b_ct1x.wls` | x471b (2026-12-22, notes 245(i)): copy of the cluster script x221_ct1exact.wls run at any point: odir = $CTDIR (per-point directory with links to the point-independent inputs), {sv |
| `x500_eval.wls` | x500_eval (2026-12-23, notes item 245(i)) = x497_eval (straight segment, exact matrices) with the boundary taken in the FRAME. |
| `x503_eval.wls` | x503_eval (2026-12-23) = x500_eval with real zeros of the denominators on the segment passed on both sides (see the comment at "x503" below); |
| `x507_eval.wls` | x507_eval (2026-12-23, notes 245(i)) = x503_eval reading the SYMBOLIC matrices B_t(s,t,d), B_s(s,t,d) (kf/<F>/K_dtE_st.txt, K_dsE_st.txt of |
| `x508_arr.sh` | x508_arr.sh <famlist> <s1> <t1>: array task i = masters of the i-th family at (s1,t1) from the symbolic matrices (x509_eval.wls). |
| `x509_eval.wls` | x509_eval (2026-12-23) = x507_eval + 7th argument cmpSide (default -1): side of the real zeros in the comparison run.  cmpSide = 1: |
| `x516_pt3.sh` | x516_pt3.sh <list> <fam\|dir> <s1> <t1> <y1> (2026-12-23, notes 245(i)): array task i = i-th entry of <list>.  The exact pieces of the |
| `x517_arr.sh` | x517_arr.sh <famlist> <s1> <t1> <y1> [nn = 64] [digits = 60]: array task i = i-th family at the general point (s1, t1, s23 = y1): |
| `x517_eval.wls` | x517_eval (2026-12-23, notes 245(i)): masters at a GENERAL point (s1, t1, s23 = y1) = x512_eval with the third direction: |
| `x517b_arr.sh` | x517b_arr.sh <famlist> <s1> <t1> <y1> [nn = 64] [digits = 60] [btag \| none] (= x517_arr.sh with the boundary tag of x517b_eval): array task i = i-th family at the general point (s1 |
| `x517b_eval.wls` | x517b_eval (2026-12-23) = x517_eval with (1) 9th argument btag: the boundary is read from Kfam/<F><suf>_tr200.m.<btag> when that file |
| `x517c_arr.sh` | x517c_arr.sh: as x517b_arr.sh with x517c_eval.wls; the matrices on the segment (x516) are made only if the symbolic ones (y02) are absent. |
| `x517c_eval.wls` | x517c_eval (2026-12-23) = x517b_eval reading the matrices B_t, B_s, B_s23 SYMBOLIC in (s, t, s23, d) (kf/<F>/K_d{t,s,y}E_st4.txt of |
| `x517e_arr.sh` | x517e_arr.sh = x517c_arr.sh with x517e_eval.wls (segment matrices preferred, three transports as three processes: use -c4). |
| `x517e_eval.wls` | x517e_eval (2026-12-23) = x517c_eval with (1) the segment matrices of x516 preferred to the symbolic files, (2) the three transports |
| `x517f_arr.sh` | x517f_arr.sh (2026-12-25) = x517e_arr.sh with x517f_eval.wls (node series cleared after each piece of the path: the memory no |
| `x517f_eval.wls` | x517f_eval.wls (2026-12-25) = x517e_eval.wls with the node series cleared after each piece of the path: the memory no longer grows |
| `x517g_eval.wls` | x517g_eval.wls (2026-12-26) = x517f_eval.wls with three more values of the env X517_PART, for integrals along the path: |
| `x518_assemble.wls` | x518_assemble (2026-12-23, notes 245(i)) = x470i_assemble at a GENERAL point (s1, t1, s23 = y1): masters of x517 |
| `x518b_assemble.wls` | x518b_assemble (2026-12-23) = x518_assemble with 8th argument btag: masters Kfam/<F>_ev517_<pt>.<btag>.m, output hat518_<pt>.<btag>.m. |
| `x518c_assemble.wls` | x518c_assemble (2026-12-23) = x518b_assemble without the double count of F149, F150, F151 (see the comment at dirsOf), and with a fix mode |
| `x518d_assemble.wls` | x518d_assemble (2026-12-23) = x518c_assemble with F93 read from the dirs _g1s3, _g2s3 and a general fix mode (env X518_FIX, X518_SUB, |
| `x518e_assemble.wls` | x518e_assemble (2026-12-23) = x518d_assemble with the family loop as an array (env X518_ONLY, X518_MERGE; see the comment at ev). |
| `x519_fhat.sh` | x519_fhat.sh <s> <t> <s23> [nn = 64] [digits = 60] (2026-12-23, notes 245(i)): F-hat_1, F-hat_2 at O(alphaS^3), all channels, at a general |
| `x519b_fhat.sh` | x519b_fhat.sh <s> <t> <s23> [nn = 64] [digits = 60] [btag \| none] (2026-12-23, notes 245(i); = x519_fhat.sh with the boundary tag btag, |
| `x519c_fhat.sh` | x519c_fhat.sh: as x519b_fhat.sh with x517c (symbolic matrices of y02_st4.sh when present). |
| `x519d_fhat.sh` | x519d_fhat.sh <s> <t> <s23> [nn] [digits] [btag \| none] [ctdig \| none]: as x519c_fhat.sh with a 7th argument ctdig = digits of the |
| `x519e_fhat.sh` | x519e_fhat.sh = x519d_fhat.sh with the assembly x518c_assemble.wls (F149, F150, F151 counted once: only their _g1, _g2 dirs). |
| `x519f_fhat.sh` | x519f_fhat.sh = x519e_fhat.sh with the assembly x518d_assemble.wls and the dir list x485e_dirs.txt (F93 gluon rows from F93_g1s3, F93_g2s3). |
| `x519g_fhat.sh` | x519g_fhat.sh = x519f_fhat.sh with the assembly as an array (x518e_assemble.wls: one task per family, then the sum; minutes instead of |
| `x519h_fhat.sh` | x519h_fhat.sh = x519g_fhat.sh with the masters by x517e_arr.sh (segment matrices from the traces instead of restricting the symbolic |
| `x519i_fhat.sh` | x519i_fhat.sh (2026-12-23) = x519h_fhat.sh with the corrected cut library: the link x217_mpl2.m of the point directory goes to |
| `x519j_fhat.sh` | x519j_fhat.sh (2026-12-25) = x519i_fhat.sh with (1) the masters by x517f_arr.sh (memory independent of the number of path pieces), |
| `x520_ctline.wls` | x520_ctline (2026-12-24, notes 245(i)): the line convolution of x220k (= x471b_ctline) without the expansion into words. |
| `x521_ct.wls` | x521_ct (2026-12-24, notes 245(i)): counterterms of all five channels at a point from the quadrature lines of x520 (numbers), replacing |
| `x522_ctpt.sh` | x522_ctpt.sh <s1> <t1> (2026-12-24, notes 245(i)): counterterms of all five channels at (s1, t1, 1/3) by the quadrature route. |
| `x528_ct.wls` | x521_ct (2026-12-24, notes 245(i)): counterterms of all five channels at a point from the quadrature lines of x520 (numbers), replacing |
| `x528_ctline.wls` | x520_ctline (2026-12-24, notes 245(i)): the line convolution of x220k (= x471b_ctline) without the expansion into words. |
| `x529_dump.wls` | x529_dump (2026-12-31): the integrand of one counterterm line as exact rational functions of y, for the closed-form integration in Python (ct_exact/). |
| `x529_run.sh` | x529_run.sh: dump of the 36 counterterm lines at (61/20,-13/25,3/10) |
| `x530_gen.py` | writes the export scripts `x530/x530_<set>.wls` for the subtraction lines of all other sets: `x529_dump.wls` with the kernel block of the line script of the set |
| `x530_list.sh`, `x530_run.sh`, `x530_cmp.sh` | list of the 396 lines, their export, and the comparison of the closed form with the numerical integration |
| `x84_pfmap.wls` | x84_pfmap (2026-12-06, item 158): raw diagram (x81) -> family integrals, no FeynCalc. |
| `x84b_pfmap.wls` | x84b_pfmap (2026-12-23) = x84_pfmap with a stride selection of the diagrams (see the comment at the file list). |
| `x84c_pfmap.wls` | x84c_pfmap (2026-12-23) = x84b_pfmap with compressed, pre-bucketed output and completion markers (see the comment at the output loop); |
| `x86_famsum.wls` | x86_famsum (2026-12-06, item 159): sum of the family integrands of one channel/spin (x84 output pf_raw_<ch>_<spin>/) per family, |
| `x88_ratsetup_family.wls` | x88_ratsetup_family (2026-12-06, item 159): m12 for one family of allch_e/families.m: the exported system kf/<fam>/input_kira |
| `x88g_ratsetup_family.wls` | x88g_ratsetup_family (2026-12-18, notes item 245) = x88_ratsetup_family for the gluon channels: directory kf/<fam><GF_TAG>/ (environment GF_TAG), family sums from the |
| `x88h_ratsetup_family.wls` | x88h_ratsetup_family (2026-12-24) = x88g_ratsetup_family with the cut applied before the work per coefficient, and timings. |
| `x96b_batch.py` | x96b_batch (2026-12-06, item 166): the region test of x96 for every exponent block of every family (EXP lines of |
| `y01_bdry.sh` | y01_bdry.sh <famlist> [hp = 100] [pg = 80] (2026-12-23, notes 245(i)): array task i = i-th family.  The boundary at the base point |
| `y02_st4.sh` | y02_st4.sh <list> <fam\|dir> (2026-12-23, notes 245(i)): the exact pieces with s, t AND s23 symbolic (and d), i.e. x506 without "set s23 1/3", |
| `y08_xx.sh` | y08_xx.sh <famlist> <tag> <suf> <s1> <t1> <y1> (2026-12-23, notes 245(i)): array task i = i-th family of <famlist>. |
| `y08_xxsetup.wls` | y08_xxsetup (2026-12-23, notes 245(i)): x87_kira_family (stage 1) and x88_ratsetup_family (stage 2) for ONE family and ONE |
| `y09_ct.wls` | y09_ct (2026-12-23, notes 245(i)) = x528_ct for the transversity block XX of qq: lines in_u_u_qq, out_u_u_qq of y09_ctline, CT_1 from |
| `y09_ct1xx.wls` | y09_ct1xx (2026-12-23, notes 245(i)) = x471b_ct1x for the transversity block XX of qq: only the diagonal entries (a transversely |
| `y09_ctline.wls` | y09_ctline (2026-12-23, notes 245(i)) = x528_ctline for the transversity block XX of qq: kernel u<-u = 2 CF (2x/(1-x)_+ + 3/2 delta), |
| `y101_hardcuts.py` | y101_hardcuts.py (2026-12-24): for a two-loop family with two pairs (lines differing by P = p1+p2-p3), the two-line cuts of the |
| `y102_assemble.wls` | y102_assemble.wls (2026-12-25) = y98_assemble.wls with the sums of y102_split.wls (sets fs_<ch>_<T>b_sm, rows kf/<F>_v1, kf/<F>_v2 in |
| `y102_split.wls` | y102_split (2026-12-24) = y98_split with the two-pair entries resolved by the cuts of the loop that is left when one pair is cut. |
| `y102b_rulecheck.wls` | y102b_rulecheck (2026-12-24): the rule of y102_split read off the stored master values.  For each of the twelve families with two pairs |
| `y103_cutrows.sh` | y103_cutrows.sh <famlist> <tag> <fs list> <s1> <t1> <y1> (2026-12-25): rows of a set of integrals in the system of the family with |
| `y104_der.sh` | y104_der.sh <fam> <cut line> <cut line> <indices> <s> <t> <s23> [tag = hd] (2026-12-25): the derivatives of one integral in s23, t, s |
| `y104_dereq.wls` | y104_dereq.wls (2026-12-25): derivatives of ONE integral of a family with respect to s23, t and s (at fixed other two), written as |
| `y105_assemble.wls` | y105_assemble.wls (2026-12-25) = y102_assemble.wls plus the two-pair entries in which both loops are absorptive (sets |
| `y109_cm.sh` | y109_cm.sh <integral list> <famlist> <s1> <t1> <y1> (2026-12-25; array task i = i-th family of <famlist>) |
| `y10_K1xb.wls` | y10_K1xb (2026-12-23) = y09_K1xx for the channel qqbar: int1fc_xb.m, k1fc_xb/ -> K1fc_xb.m.  Former header follows. |
| `y10_ct.wls` | y10_ct (2026-12-23) = y09_ct for the channel qqbar: ct1xb.m, lines in_u_u_qqbar, out_u_u_qqbar, output ctfc_xb.m with keys {qqbar_XX, p, mono}.  Former header follows. |
| `y10_ct1xb.wls` | y10_ct1xb (2026-12-23, notes 245(i)) = y09_ct1xx for the channel qqbar of the transversity block: the Born term of qqbar vanishes and the LO |
| `y10_ctline.wls` | y10_ctline (2026-12-23) = y09_ctline for the channel qqbar: K from K1fc_xb.m.  Former header follows. |
| `y10_k1xb.sh` | y10_k1xb.sh (2026-12-23, notes 245(i)): one-loop transversity chain of the channel qqbar: y10_map1xb (cube families of raw1_qqbar_XX), |
| `y10_map1xb.wls` | y10_map1xb (2026-12-23) = y09_map1xx for the channel qqbar (raw1_qqbar_XX): int1fc_xb.m, k1fc_xb/.  Former header follows. |
| `y10_w2xb.wls` | y10_w2xb (2026-12-23, notes 245(i)): one check of the transversity insertion for the detected antiquark.  At O(alphaS^2) the channel |
| `y110_asm.sh` | y110_asm.sh <s> <t> <s23> [btag \| none] [dependency job ids, colon separated] (2026-12-24, login node) = y90_asm.sh for the complete T-odd blocks |
| `y110_assemble.wls` | y110_assemble.wls (2026-12-25) = y105_assemble.wls with (1) a master of a pair-cut system whose value is c A(M), M not a stored master |
| `y110b_asm.sh` | y110b_asm.sh (2026-12-26) = y110_asm.sh with y110b_assemble.wls (Z of the F12 top integral with the boundary tag when |
| `y110b_assemble.wls` | y110b_assemble.wls (2026-12-26) = y110_assemble.wls with |
| `y112_transport.wls` | y112_transport.wls (2026-12-25) = x200zx_transport.wls with one more output: the masters at the end point per class and per power of |
| `y112b_node.sh` | y112b_node.sh <list of s23 values, one per line> <tag prefix> [pg = 60] (2026-12-25): array task i = masters of F12 per class at the base |
| `y112b_transport.wls` | y112b_transport.wls (2026-12-25) = y112_transport.wls with the power 0 of the nilpotent part written as the unit matrix (MatrixPower |
| `y112c_node.sh` | y112c_node.sh <list of s23 values, one per line> <tag prefix> <boundary file in Kfam for the constants> (2026-12-26) = y112b_node.sh |
| `y112c_transport.wls` | y112c_transport.wls (2026-12-26) = y112b_transport.wls with the two changes of y157_transport.wls: |
| `y113_rows.sh` | y113_rows.sh <s1> <t1> <y1> (2026-12-25, batch job, no Mathematica): the derivative rows of the F12 top integral in the system with |
| `y113_ytop.wls` | y113_ytop.wls <node list> <tag prefix> <n1> <ya> (2026-12-25): Y1 = Y'(pair 1) of the top integral T = F12[1,1,1,1,1,1,1,1,1] at the base |
| `y113b_ytop.wls` | 2026-12-25 07:55: H at the base point from its real factors; the per-class print skips the classes without a source (the run |
| `y113c_ytop.wls` | y113c_ytop.wls <node list> <tag prefix> <ya> <outer file> <output file> (2026-12-26) = y113b_ytop.wls with the interval [ya, 1/3] taken |
| `y114_seg.sh` | y114_seg.sh <list of lam values> <s1> <t1> <y1> (2026-12-25; use -c4): array task i = masters of F12 at the point |
| `y114_ztop.wls` | y114_ztop.wls <list of lam values> <s1> <t1> <y1> [panels = 4] (2026-12-25): Z = Y'(pair 1) - Y'(pair 2) = 2 Y1 - A of the top integral |
| `y114b_ztop.wls` | 2026-12-25 07:55: H is expanded from its real factors (the exponential of the logarithms gave a zero imaginary part of |
| `y114c_run.sh` | y114c_run.sh <s1> <t1> <y1> <nn> <digits> <btag> [base file] (2026-12-26, batch job, -c4): Z of the top integral of F12 at the point |
| `y114c_ztop.wls` | y114c_ztop.wls <s1> <t1> <y1> <btag> [base file = Kfam/F12_y1top_base.m] (2026-12-26): Z = 2 Y1 - A of the top integral |
| `y114d_run.sh` | y114d_run.sh = y114c_run.sh with y114d_ztop.wls; the transports are skipped when the three node files exist. |
| `y114d_ztop.wls` | y114d_ztop.wls = y114c_ztop.wls with one more key in the output: "segExact", the order through which the integral over the |
| `y114e_job.sh` | y114e_job.sh <s1> <t1> <y1> <btag> (2026-12-26, batch job, -c4): y114d_run.sh with nodes and digits read from the masters file |
| `y115_run.sh` | y115_run.sh <mode> <s1> <t1> <y1> (2026-12-25, batch job): Z of the top integral of F12 at (s1, t1, y1). |
| `y116_recon.sh` | 2026-12-25 08:15: a directory whose trace has no outputs (outs_ampE.txt empty, e.g. F10_xs, F100_bt) is skipped, not a failure. |
| `y11_assemble.wls` | y11_assemble (2026-12-23, notes 245(i)) = y09_assemble with the spin constants kept as labels: the rows of kf/<F>_xs (qq) or kf/<F>_bs |
| `y11_famsum.wls` | y11_famsum (2026-12-23, notes 245(i)) = x86_famsum for a spin block whose insertion is polynomial in spin constants (XX: ca, cb, cc of |
| `y11_xx.sh` | y11_xx.sh <ch = qq \| qqbar> <s> <t> <s23> [btag \| none] [ctdig = 38] [stage = all \| k \| ct \| asm] (2026-12-23, notes 245(i)): the transversity |
| `y11c_assemble.wls` | y11c_assemble (2026-12-23) = y11b_assemble; a row file written on the line (s, t, s23) = point + xln (2, 3, 5) (y12c_k.sh, used when a |
| `y11e_assemble.wls` | y11e_assemble (2026-12-23) = y11d_assemble with the row directory chosen by the row file (see dsel).  Former header follows. |
| `y124e_bdry.sh` | y124e_bdry.sh <famlist> [hp = 100] [pg = 80] [rpg = hp + 40] (2026-12-25): array task i = i-th family.  The boundary at the base point |
| `y124e_transport.wls` | y124e_transport = y124d_transport with the exact constants substituted before the words (block "y124e"). |
| `y127_build.sh` | y127_build.sh <N1> [<N2> ...] (2026-12-25): RatRacer rebuilt from the installed source with a shorter series window. |
| `y127_names.py` | y127_names.py <in> <out> (2026-12-25): output names ORDER[<name>,x^0] of the series route (y127_ser.sh) -> <name>, the format of |
| `y127_ser.sh` | y127_ser.sh <list> <s1> <t1> <y1> (2026-12-25): array task i = i-th directory of <list>.  Amplitude rows K exact in d at the point, |
| `y127b_ser.sh` | y127b_ser.sh <list> <s1> <t1> <y1> ["N1 N2 ..." = "8 12"] (2026-12-25) = y127_ser.sh with the numbers of series terms as an argument |
| `y127c_ser.sh` | y127c_ser.sh (2026-12-27) = y127b_ser.sh with the expansion along the line (s1 + 2x, t1 + 3x, y1 + 5x): a pivot that depends on t and s23 only |
| `y12_famsum.wls` | y12_famsum (2026-12-23, notes 245(i)): family sums of a spin block by polynomial bookkeeping only. |
| `y12_k.sh` | y12_k.sh (= y08_xx.sh with y12_xxsetup.wls) <famlist> <tag> <suf> <s1> <t1> <y1> (2026-12-23, notes 245(i)): array task i = i-th family of <famlist>. |
| `y12_xx.sh` | y12_xx.sh (= y11_xx.sh with the rows of y12_k.sh) <ch = qq \| qqbar> <s> <t> <s23> [btag \| none] [ctdig = 38] [stage = all \| k \| ct \| asm] (2026-12-23, notes 245(i)): the transversi |
| `y12_xxsetup.wls` | y12_xxsetup (2026-12-23) = y08_xxsetup with stage 2 writing the coefficients of y12_famsum as they are (no Together) and as many |
| `y12b_k.sh` | y12b_k.sh (= y12_k.sh, empty contributions exit 0) (= y08_xx.sh with y12_xxsetup.wls) <famlist> <tag> <suf> <s1> <t1> <y1> (2026-12-23, notes 245(i)): array task i = i-th family of |
| `y12c_k.sh` | y12c_k.sh (= y12b_k.sh with a last value set on the line point + xln (2, 3, 5), read at xln = 0 by y11c_assemble.wls) |
| `y12d_k.sh` | y12d_k.sh (= y12c_k.sh; the Kira export must have written system files: an export killed for memory left an empty directory and the |
| `y12e_k.sh` | y12e_k.sh <famlist> <tag> <suf> <s1> <t1> <y1> (2026-12-23, notes 245(i)): rows of one spin block from the UNION of two IBP systems, |
| `y12f_k.sh` | y12f_k.sh (2026-12-23) = y12d_k.sh with the value list {point, line through the point}: when a pivot of the trace vanishes at the point |
| `y12g_k.sh` | y12g_k.sh (2026-12-23) = y12e_k.sh (rows from the union of two exports) with the value list {point, line through the point} of y12f_k.sh. |
| `y12h_k.sh` | y12h_k.sh <F> <setup dir> <out dir> <s1> <t1> <y1> <export dir> [<export dir> ..] (2026-12-23) = y12g_k.sh with explicit directories |
| `y12i_k.sh` | y12i_k.sh (2026-12-24) = y12h_k.sh with the repeated equations of the union removed before Ratracer reads it (the exports kf/<F>, _g1, |
| `y157_transport.wls` | y157_transport (2026-12-26) = x200gch2_transport with |
| `y16_guard.py` | y16_guard.py <suffix> [<suffix> ..] (2026-12-23): for every dir kf/<F>_<suffix> with a master list of the amplitude before the |
| `y16b_guard.py` | y16b_guard.py <suffix> .. (2026-12-23) = y16_guard.py with, per lost cut integral, its relation to the family's lists: |
| `y17_show.wls` | y17_show (2026-12-23): prints the result of an assembled point (hat518 file of x518e_assemble): pole residuals and F-hat_1, F-hat_2 |
| `y17b_show.wls` | y17b_show (2026-12-23) = y17_show with plain-text output: one line per channel, structure function and monomial of Nf, cm1, cm2 |
| `y180_famsum.wls` | y180_famsum = y12_famsum for both channels at once (projection label "qp\|G" etc.); usage: qo UU part\|merge as y12_famsum (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q |
| `y180_tag2.wls` | y180_tag2 = x426_tag1 for the two-loop diagrams: {type, photons on the p line, photons on the k1 line} (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, |
| `y181_K1.wls` | y181_K1 = x212q_K1q (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, at O(alphaS^3).  Labels: r = e_q'/e_q; in the one-loop |
| `y181_map1.wls` | y181_map1 = x210q_mapq (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, at O(alphaS^3).  Labels: r = e_q'/e_q; in the one-loop |
| `y182_ct.wls` | y182_ct = x521_ct (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, at O(alphaS^3).  Labels: r = e_q'/e_q; in the one-loop |
| `y182_ct1.wls` | y182_ct1 = x471b_ct1g (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, at O(alphaS^3).  Labels: r = e_q'/e_q; in the one-loop |
| `y182_ctline.wls` | y182_ctline = x520_ctline (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, at O(alphaS^3).  Labels: r = e_q'/e_q; in the one-loop |
| `y182_lines.sh` | y182_lines.sh (2026-12-27): counterterm line number SLURM_ARRAY_TASK_ID = 0..11 of q -> q', q -> qbar' (env CTDIR, CTOUT, CTPT); an existing file is kept. |
| `y183_assemble.wls` | y183_assemble = x518e_assemble for the rows kf/<F>_qo; output hatqo_<pt>.m (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, at O(alphaS^3).  Labels: r  |
| `y183b_assemble.wls` | y183b (2026-12-27): rows reconstructed on a line through the point are taken at xln = 0.  y183_assemble = x518e_assemble for the rows kf/<F>_qo; output hatqo_<pt>.m (2026-12-27): c |
| `y184_k.sh` | y184_k.sh <"pt1" "pt2" ..>  (2026-12-27): array task i = i-th family of fams_all.txt; amplitude rows of q -> q', q -> qbar' in kf/<F>_qo. |
| `y185_run.sh` | y185_run.sh (2026-12-27): whole chain for q -> q', q -> qbar' at O(alphaS^3) at the points of $PTS; login node, submits only.  Rows are |
| `y187b_ptrace.sh` | y187b_ptrace.sh <F> <dir> <export dir> <s1> <t1> <y1> (2026-12-27): rows K_ampE_<pt>.txt of kf/<dir> from a trace that is BUILT at the point. |
| `y188_K1pt.wls` | y188_K1pt = y37_K1pt (2026-12-27): HELICITY block of q -> q' (qp) and q -> qbar' (qpb), q' another flavour.  Labels: r = e_q'/e_q; one-loop and counterterm files |
| `y188_assemble.wls` | y188_assemble = y183b_assemble (2026-12-27): HELICITY block of q -> q' (qp) and q -> qbar' (qpb), q' another flavour.  Labels: r = e_q'/e_q; one-loop and counterterm files |
| `y188_ct.wls` | y188_ct = y182_ct (2026-12-27): HELICITY block of q -> q' (qp) and q -> qbar' (qpb), q' another flavour.  Labels: r = e_q'/e_q; one-loop and counterterm files |
| `y188_ct1.wls` | y188_ct1 = y35_ct1 with the flavour table of y182_ct1 (2026-12-27): HELICITY block of q -> q' (qp) and q -> qbar' (qpb), q' another flavour.  Labels: r = e_q'/e_q; one-loop and cou |
| `y188_ctline.wls` | y188_ctline = y37_ctline (2026-12-27): HELICITY block of q -> q' (qp) and q -> qbar' (qpb), q' another flavour.  Labels: r = e_q'/e_q; one-loop and counterterm files |
| `y188_famsum.wls` | y188_famsum = y180_famsum (2026-12-27): HELICITY block of q -> q' (qp) and q -> qbar' (qpb), q' another flavour.  Labels: r = e_q'/e_q; one-loop and counterterm files |
| `y188_k.sh` | y188_k.sh <"pt1" ..> (2026-12-27) = y184_k.sh for the helicity block of q -> q', q -> qbar': rows kf/<F>_qoh from fs_qoh_HH_sm with the |
| `y188_lines.sh` | y188_lines.sh (2026-12-27): counterterm line SLURM_ARRAY_TASK_ID = 0..15 of the helicity block of q -> q', q -> qbar' (env CTDIR, CTOUT, CTPT). |
| `y188_mapq.wls` | y188_mapq = y35_mapq (2026-12-27): HELICITY block of q -> q' (qp) and q -> qbar' (qpb), q' another flavour.  Labels: r = e_q'/e_q; one-loop and counterterm files |
| `y189_run.sh` | y189_run.sh (2026-12-27): whole chain for the helicity block of q -> q', q -> qbar' at (61/20, -13/25, 3/10); login node, submits only. |
| `y192_rows.sh` | y192_rows.sh <qo\|qoh> <s> <t> <s23> (2026-12-28): array task i = i-th line of y192_dirs_<tag>.txt; rows of q -> q', q -> qbar' at the point from the |
| `y193_mu.wls` | y193_mu (2026-12-28): scale dependence of the O(alphaS^3) hats at s23 > 0, all blocks, from the stored counterterm files; no integral is computed. |
| `y193_show.wls` | y193_show (2026-12-28): numbers from hatmu_<pt>.m at given scales.  usage: y193_show.wls <s> <t> <s23> <muF^2/Q^2> <muR^2/Q^2> [digits] |
| `y193b_mu.wls` | y193b_mu (2026-12-28) = y193_mu + the blocks "HH, standard MSbar", "HH flavour change, standard MSbar" (second-order helicity scheme term, hatz2_<pt>.m of y195_ms.wls, |
| `y195_ms.wls` | y195_ms (2026-12-28): helicity hats in the standard MSbar scheme, second-order scheme term included; no integral. |
| `y195_z2.m` | y195_z2.m (2026-12-28): second-order helicity scheme term, a_s = alphaS/(4 Pi), regular at x < 1, per flavour, labels "final<-initial". |
| `y22_K1.wls` | y22_K1 (2026-12-23, notes 245(i), class 4) = x212b_K1fc4 for the linear-gluon blocks: usage y22_K1.wls <out> <set> with |
| `y22_born.wls` | y22_born (2026-12-23, notes 245(i), class 4) = x214_born for the linear-gluon blocks: usage y22_born.wls <set>, set = LI (channel gq, |
| `y22_k1.sh` | y22_k1.sh <out> <set> <tag> [<tag> ..] (2026-12-23, notes 245(i), class 4): one-loop chain of the linear-gluon blocks, as y10_k1xb.sh: |
| `y22_k1gg.sh` | y22_k1gg.sh <set> (2026-12-23, notes 245(i), class 4): one-loop gg chain of a linear-gluon block up to the reductions: |
| `y22_map1.wls` | y22_map1 (2026-12-23, notes 245(i), class 4) = y10_map1xb for the linear-gluon blocks: usage y22_map1.wls <out> <tag> [<tag> ..], |
| `y23_K1gg.wls` | y23_K1gg (2026-12-23, notes 245(i), class 4) = x471b_K1gg for the gg channel with one linearly polarized gluon, env CTSET = LI |
| `y23_ct.sh` | y23_ct.sh <LI\|LO> <s> <t> <s23> [ctdig = 38] (2026-12-23, notes 245(i), class 4): counterterm of one linear-gluon set at a point, as the |
| `y23_ct.wls` | y23_ct (2026-12-23, notes 245(i), class 4) = x528_ct for the linear-gluon blocks, env CTSET = LI \| LO: lines of y23_ctline, CT_1 of |
| `y23_ct1.wls` | y23_ct1 (2026-12-23, notes 245(i), class 4) = x471b_ct1g for the linear-gluon blocks, env CTSET = LI (incoming gluon linear: gq, gg) |
| `y23_ctline.wls` | y23_ctline (2026-12-23, notes 245(i), class 4) = x528_ctline for the linear-gluon blocks, env CTSET = LI \| LO: the one-loop |
| `y23_kernL.m` | y23_kernL.m (2026-12-23, notes 245(i), class 4): evolution kernels of the linearly polarized gluon (no mixing with quarks or with the |
| `y24_rows.sh` | y24_rows.sh <famlist> <tag> <fs list> <s1> <t1> <y1> (2026-12-23, notes 245(i), class 4): array task i = i-th family of <famlist>. |
| `y24b_rows.sh` | y24b_rows.sh (2026-12-24) = y24_rows.sh calling y12i_k.sh (union of the exports without repeated equations). |
| `y25_asm.sh` | y25_asm.sh <LI\|LO\|LL> <s> <t> <s23> [btag \| none] [dependency job ids, colon separated] (2026-12-23, notes 245(i), classes 4 and 5): |
| `y25_assemble.wls` | y25_assemble (2026-12-23, notes 245(i), class 4) = y11e_assemble for the linear-gluon sets, env Y25_SET = LI (incoming gluon linear: |
| `y25b_asm.sh` | y25b_asm.sh = y25_asm.sh with 4 cores and a 3 h limit (8 cores / 6 h stays pending with my priority), submitted through wkenv.sh. |
| `y27_K1gg.wls` | y27_K1gg (2026-12-23, notes 245(i), class 5) = y23_K1gg for the two linear-linear blocks of the channel gg at once.  Raw coefficients |
| `y27_ct.sh` | y27_ct.sh <s> <t> <s23> [ctdig = 38] [dependency job ids, colon separated] (2026-12-23, notes 245(i), class 5): one-loop coefficients, the |
| `y27_ct.wls` | y27_ct (2026-12-23, class 5) = y23_ct for the linear-linear blocks of gg: CT = 2 b0/eps omega_2 - (1/eps) (line in + line out). |
| `y27_k1ll.sh` | y27_k1ll.sh (2026-12-23, class 5): one-loop chain of the two linear-linear gg blocks up to the reductions: y27_map1 (tags gg_L22, gg_L33 -> int1fc_LLgg.m, k1fc_LLgg/C*/), Kira per  |
| `y27_map1.wls` | y27_map1 (2026-12-23, class 5) = y22_map1 with the labels of the linear-linear sets (tags gg_L22, gg_L33: ca and cb). |
| `y27_w2ll.wls` | y27_w2ll (2026-12-23, notes 245(i), class 5): the one validation of the linear-linear gg blocks, at O(alphaS^2) (tree level for gg). |
| `y27b_k1ll.sh` | y27b_k1ll.sh (= y27_k1ll.sh with the parallel map y27b_map1.wls) |
| `y27b_map1.wls` | y27b_map1 (2026-12-23) = y27_map1 with the per-file step and the sums run on subkernels (the gg sets are 6 to 50 times larger than gq). |
| `y27c_k1p.sh` | y27c_k1p.sh <out> <raw1 tag> [<raw1 tag> ..] (= y27b_k1ll.sh for any set: parallel map y27b_map1.wls, then Kira per family) |
| `y28_assemble.wls` | y28_assemble (2026-12-23, notes 245(i), class 5) = y25_assemble for the two linear-linear blocks of the channel gg, reference pairs |
| `y28b_asm.sh` | y28b_asm.sh <s> <t> <s23> [btag \| none] [dependency job ids, colon separated] (2026-12-23, class 5): as "y25_asm.sh LL" with y28b_assemble.wls |
| `y28b_assemble.wls` | y28b_assemble (2026-12-23, notes 245(i), class 5) = y28_assemble reading the rows kf/<F>_l4 (y24_rows.sh with fs_gg_L22_sm, fs_gg_HS_sm, |
| `y31_K1.wls` | y31_K1 (2026-12-23, notes 245(i), class 3) = y22b_K1 for the helicity blocks HH: usage y31_K1.wls <out> [<uu file>] with int1fc_<out>.m, |
| `y31_born.wls` | y31_born (2026-12-23, notes 245(i), class 3) = y22_born for the helicity blocks HH: channels qq, gq, qg (raw0_<ch>_HH of y30_raw0_hel). |
| `y33_kernH.m` | y33_kernH.m (2026-12-23, notes 245(i), class 3): evolution kernels of the helicity (longitudinally polarized) densities and |
| `y35_K1gg.wls` | y35_K1gg (2026-12-23, notes 245(i), class 3) = y23_K1gg / y27_K1gg for the helicity block of the channel gg: raw coefficients K_raw |
| `y35_K1q.wls` | y35_K1q (2026-12-23, notes 245(i), class 3) = x212q_K1q for the helicity blocks: usage y35_K1q.wls <out> with int1fc_<out>.m and |
| `y35_ct.sh` | y35_ct.sh <s> <t> <s23> [ctdig = 38] [dependency job ids, colon separated] (2026-12-23, notes 245(i), class 3): counterterms of the helicity |
| `y35_ct.wls` | y35_ct (2026-12-23, notes 245(i), class 3) = x528_ct / y23_ct for the helicity blocks HH of all five channels: lines of y35_ctline, |
| `y35_ct1.wls` | y35_ct1 (2026-12-23, notes 245(i), class 3) = x471b_ct1x + x471b_ct1g for the helicity blocks HH of all five channels.  Changes: |
| `y35_ctline.wls` | y35_ctline (2026-12-23, notes 245(i), class 3) = x528_ctline / y23_ctline for the helicity blocks HH of all channels.  Changes: |
| `y35_k1q.sh` | y35_k1q.sh (2026-12-23, class 3): flavour-summed one-loop tables of the helicity blocks for the gluon-channel counterterm lines: |
| `y35_mapq.wls` | y35_mapq (2026-12-23, notes 245(i), class 3) = y27b_map1 with the flavour weights of x210q_mapq, kept per channel: usage |
| `y35_w2gg.wls` | y35_w2gg (2026-12-23, notes 245(i), class 3) = y31_w2 for the channel gg: the one validation of the gg helicity block at O(alphaS^2) |
| `y36_asm.sh` | y36_asm.sh <s> <t> <s23> [btag \| none] [dependency job ids, colon separated] (2026-12-23, notes 245(i), class 3): submits the assembly of the |
| `y36_assemble.wls` | y36_assemble (2026-12-23, notes 245(i), class 3) = y25_assemble for the helicity blocks HH (reference pairs {4,4}) of all five channels. |
| `y37_K1pt.wls` | y37_K1pt (2026-12-23, notes 245(i), class 3) = y35_K1gg for any one-loop set: usage y37_K1pt.wls <out>, env CTDIR, CTPT = s,t,s23. |
| `y37_cmp.wls` | y37_cmp (2026-12-23, notes 245(i), class 3): the mirror-reduced raw set HM against the full raw helicity set at one loop, at the point: |
| `y37_ct.sh` | y37_ct.sh <v\|c> <s> <t> <s23> [ctdig = 38] (2026-12-23, notes 245(i), class 3): helicity blocks HH at a point, replaces y35_ct.sh. |
| `y37_ctline.wls` | y37_ctline (2026-12-23) = y35_ctline with every one-loop coefficient file already on the line (K1fc4_HH_<line>.m, K1fc_q_HH_<line>.m, |
| `y37_w2.wls` | y37_w2 (2026-12-23) = y31_w2 with the block coefficients of the point file K1fc4_HH_pt.m (y37_K1pt HH4) at CTPT.  Former header follows. |
| `y46d_orient.py` | y46d_orient.py (2026-12-23): side of the loop for every two-particle cut of the stored forward diagrams (e40_amps(_ch).m, distinct |
| `y48_famsum.wls` | y48_famsum (2026-12-23) = y11_famsum reading the bucket files of x84c_pfmap.wls (part w reads 1/16 of the data, binary, instead of |
| `y48b_famsum.wls` | y48b_famsum (2026-12-23) = y48_famsum with per-family part files, so that the merge holds one family at a time. |
| `y50_famsum.wls` | y50_famsum (2026-12-23, notes: T-odd blocks, second part) = y48b_famsum with the sign weights of the T-odd blocks (see the comment at |
| `y51_zbdry.wls` | y51_zbdry.wls (2026-12-23, notes: T-odd blocks, second part): boundary rows of the pair-difference absorptive vector |
| `y51b_zbdry.wls` | y51b_zbdry.wls (2026-12-24, notes: T-odd blocks, second part) = y51_zbdry.wls with the definitions of the boundary driver that made the |
| `y51c_zbdry.wls` | y51c_zbdry.wls (2026-12-24) = y51b_zbdry.wls with $RecursionLimit = 8192 (y51b: the top-level loop was aborted by the recursion limit |
| `y51d_zbdry.wls` | y51d_zbdry.wls (2026-12-24) = y51c_zbdry.wls with the loop over the class -1 terms of a factorised master written without the iterator |
| `y52_todd.sh` | y52_todd.sh <famlist> [pg = 60] (2026-12-23): array task i = i-th family with two-pair masters.  The base-point boundary of the T-odd |
| `y52d_todd.sh` | y52d_todd.sh <famlist> [pg = 60] (2026-12-24) = y52_todd.sh with y51d_zbdry.wls (libraries of the newest boundary driver). |
| `y54_asm.sh` | y54_asm.sh (2026-12-24) = y36_asm.sh for the T-odd blocks (y54_assemble.wls; rows kf/<F>_t1, _t2; masters incl. Kfam/<F>_ev517_<pt>.todd.m; |
| `y54_assemble.wls` | y54_assemble (2026-12-24, notes: T-odd blocks, second part) = y36_assemble for the T-odd blocks (class 6): |
| `y56_ctT.wls` | y56_ctT (2026-12-24, notes: T-odd counterterm): counterterm of the T-odd blocks at a point with s23 > 0. |
| `y56_job.sh` | y56_job.sh <s> <t> <s23> [ctdig = 38] [eta = 1] (2026-12-24): counterterm of the T-odd blocks at a point; runs inside sbatch |
| `y56_map1.wls` | y56_map1 (2026-12-24, T-odd counterterm) = y27b_map1 with a weight per diagram: sigma = +1 (loop in the amplitude, L), -1 (loop in the |
| `y56_side1.py` | y56_side1.py (2026-12-24): side of the loop in the ONE-loop forward diagrams e51_amps1_<ch>.m (distinct in/out momenta: left = pi, qi, |
| `y56b_map1.wls` | y56b_map1 (2026-12-24) = y56_map1 with the Kira bound r at least 4 (the number of lines of the box sector): after the weights the family |
| `y56c_ctT.wls` | y56c_ctT (2026-12-24) = y56_ctT with the i0 of the hard integrals on the time-like invariants only (function sh).  With the same |
| `y56c_job.sh` | y56c_job.sh (= y56_job.sh with y56b_map1.wls and y56c_ctT.wls) <s> <t> <s23> [ctdig = 38] [eta = 1] (2026-12-24): counterterm of the T-odd blocks at a point; runs inside sbatch |
| `y59_dup.sh` | y59_dup.sh <F> [<F> ..] (2026-12-24): how much of the union of the IBP exports kf/<F>, _g1, _g2 (the system of y24_rows.sh / y12h_k.sh) |
| `y61_recon.sh` | y61_recon.sh <famlist> <s1> <t1> <y1> (2026-12-24): array task i = i-th family.  Amplitude rows of every polarized block at a new |
| `y65_kjob.py` | y65_kjob.py <F> <kira dir> <extra.eqns> [<extra.eqns> ..] [--specs <job.yaml> ..]   (2026-12-24) |
| `y65_rows.sh` | y65_rows.sh <famlist> <tag> <fs list> <s1> <t1> <y1> [<spec suffixes, default 0,g1,g2>] (2026-12-24) = y24b_rows.sh with the block's |
| `y65b_rows.sh` | y65b_rows.sh (2026-12-24) = y65_rows.sh with the integrals of the keep list (production masters and discontinuity masters) added to |
| `y68_pre.py` | y68_pre.py <F> <kira dir> <file with integrals> [..] --specs <job.yaml> [..]   (2026-12-24) |
| `y68_rows.sh` | y68_rows.sh <famlist> <tag> <fs list> <s1> <t1> <y1> (2026-12-24) = y65b_rows.sh with the block's system SELECTED from the existing |
| `y69_pre.py` | y69_pre.py (2026-12-24) = y68_pre.py that also writes <kira dir>/exports.txt: the smallest set (by size) of the old exports whose |
| `y69_rows.sh` | y69_rows.sh (2026-12-24) = y68_rows.sh reading only the old exports that are needed: y69_pre.py picks the smallest set of exports |
| `y76_keys.wls` | y76_keys (2026-12-24): the family integrals that occur in a mapped set, without any sum. |
| `y76_live.py` | y76_live.py <file with lines F[i1,..,i9]> <file with the non-trivial sector ids> (2026-12-24): the integrals in non-trivial sectors |
| `y76_presel.sh` | y76_presel.sh <famlist> <tag> <sets, comma separated, e.g. qq_HH,qqbar_HH> (2026-12-24): the Kira part of y69_rows.sh (supplement and |
| `y80_margin.py` | y80_margin.py <tag> (2026-12-24, batch job, read-only): is the margin in the coverage rule of y68_pre/y69_pre needed? |
| `y80b_margin.py` | y80b_margin.py <tag> (= y80_margin.py with the cut criterion of the guard in the clean test) |
| `y81_pre.py` | y81_pre.py (2026-12-24) = y69_pre.py without the margin, in the coverage test and in the seed lines of the supplement. |
| `y81_presel.sh` | y81_presel.sh = y76_presel.sh with y81_pre.py (no margin) and the supplement in kf/<F>_<tag>y (kf/<F>_<tag>x holds supplements of |
| `y81_rows.sh` | y81_rows.sh = y69_rows.sh with y81_pre.py (coverage and supplement seed lines without the margin), supplement in kf/<F>_<tag>y, |
| `y81b_presel.sh` | y81b_presel.sh = y81_presel.sh with an empty supplement accepted (see the comment at the supplement step; F128 h1). |
| `y88_pack.sh` | y88_pack.sh <n> <log prefix> <script> <args..> (2026-12-24): array task a runs <script> <args> for the families number (a-1)*n+1 .. a*n |
| `y88_presel.sh` | y88_presel.sh = y81b_presel.sh with the cut imposed first (y88b_cut.awk; notes of 2026-12-24 09:00): the integrals of the set without a cut |
| `y88_rows.sh` | y88_rows.sh = y81_rows.sh with the cut imposed first (y88b_cut.awk, as y88_presel.sh): the amplitude equations keep only the integrals |
| `y88c_rows.sh` | y88c_rows.sh (2026-12-24) = y88_rows.sh with the setup x88h_ratsetup_family.wls (the cut applied inside the setup, before Together and the strings). |
| `y90_asm.sh` | y90_asm.sh <LI\|LO\|HH\|LL\|TO> <s> <t> <s23> [btag \| none] [dependency job ids, colon separated] (2026-12-24, login node): the assemblies |
| `y90_job.sh` | y90_job.sh <part\|final> <NT> <parts dir> <Y25_SET or -> <script.wls> <args..> (2026-12-24): worker of y90_asm.sh |
| `y90_y25_assemble.wls` | y90_y25_assemble.wls (2026-12-24) = y25_assemble.wls with the per-family work in array tasks (see the y90 comment). |
| `y90_y28b_assemble.wls` | y90_y28b_assemble.wls (2026-12-24) = y28b_assemble.wls with the per-family work in array tasks (see the y90 comment). |
| `y90_y36_assemble.wls` | y90_y36_assemble.wls (2026-12-24) = y36_assemble.wls with the per-family work in array tasks (see the y90 comment). |
| `y90_y54_assemble.wls` | y90_y54_assemble.wls (2026-12-24) = y54_assemble.wls with the per-family work in array tasks (see the y90 comment). |
| `y98_assemble.wls` | y98_assemble.wls (2026-12-24, notes: T-odd assembly, two causes) = y90_y54_assemble.wls for the part of the T-odd blocks that the |
| `y98_split.wls` | y98_split (2026-12-24, notes: T-odd assembly, two causes): the T-odd family sums of y50_famsum.wls split by the pairs of the index |
| `z1_K1pt.wls` | z1_K1pt (2026-12-28) = y37_K1pt for the z sets: usage z1_K1pt.wls <out> <set>, env CTDIR, CTPT.  Blocks by the table zcomb of zblk.m (signs included), channel keys |
| `z1_map.wls` | z1_map (2026-12-28) = y35_mapq for the z sets: usage z1_map.wls <out> <tag> .. (raw1_<tag>/); labels as found (PK, KK, EP, EK); every tag is kept as a channel key, |
| `z1_prep.sh` | z1_prep.sh <out> <raw1 tag> .. (2026-12-28): point-independent one-loop part of the z chain: completeness of the raw sets (number of diagrams as raw1_<ch>_UU), |
| `z8_raw.wls` | z8_raw (2026-12-28) = y194_raw + vector-axial coupling on a closed quark loop (see "z8" below).  Former header follows. |
| `z8_test.wls` | z8_test (2026-12-28): order alphaS, gamma5 insertion of z8_raw on the open quark line against the helicity blocks, D = 4, at rational kinematics: |
| `z_asm.wls` | z_asm (2026-12-28) = y36_assemble for the z sets: env ZSET = set of zblk.m, ZROWS = comma list of row suffixes (kf/<F>_<suffix>), rows with keys |
| `z_born.wls` | z_born (2026-12-28) = y31_born for the z sets: Born shapes c = Res_{s23=0} of the tree forward functions raw0_<raw set>/, combined by zcomb of zblk.m (signs |
| `z_ct.sh` | z_ct.sh <s> <t> <s23> <out> <dep or none> <set> .. (2026-12-28): counterterms of the z sets at a point (login node, after source wkenv.sh; submits only): |
| `z_ct.wls` | z_ct (2026-12-28) = y35_ct for the z sets (env ZSET): lines of z_ctline, CT_1 of z_ct1; the lines z<-z only next to helicity kernels.  Output $CTOUT/ct9.m. |
| `z_ct1.wls` | z_ct1 (2026-12-28) = y35_ct1 for the z sets (env ZSET): kernels of the incoming line and of the detected line by zker of zblk.m (U: tables of x221g_ct1 / y182_ct1, |
| `z_ctline.wls` | z_ctline (2026-12-28) = y37_ctline for the z sets (env ZSET): kernels by zker, powers by zpow, one-loop blocks K1z_<set>_<line>.m (signs included). |
| `z_ew.m` | z_ew.m (2026-12-28): photon, Z and W exchange from the vector-current blocks.  Massless quarks, vertex  v gamma^mu - a gamma^mu gamma5. |
| `z_ewshow.wls` | z_ewshow (2026-12-28): photon, Z and W structure functions of the O(alphaS^3) hats from hatsf_<pt>.m by the rules of z_ew.m. |
| `z_fin.sh` | z_fin.sh <s> <t> <s23> <tag of the masters or none> <rows "z1:<job> z2:<job> .." or none> (2026-12-28): login node, after source wkenv.sh; submits only.  Per z set one job: assembl |
| `z_lines.sh` | z_lines.sh <set> (2026-12-28): list line\|kernel\|channel\|projection of the collinear lines of a z set (kernel types and channels as zblk.m) |
| `z_mu.wls` | z_mu (2026-12-28): scale dependence (formula of y193_mu.wls) and second-order helicity scheme term (formula of y195_ms.wls) of the z sets at s23 > 0. |
| `z_sf.m` | z_sf.m (2026-12-28): photon-nucleon structure functions from the projections of the partonic tensor W^(mu nu), Q = 1. |
| `z_sfall.wls` | z_sfall (2026-12-28): all structure functions of the O(alphaS^3) hats at a point: photon exchange (every spin block, with cos phi, cos 2 phi, polarized lepton) and |
| `zblk.m` | zblk.m (2026-12-28): the block table of the z chain (azimuthal projections PK, KK; polarized lepton EP, EK); read by z1_K1pt, z_born, z_ct1, z_ctline, |
| `x257f_hs.wls` | x257f_hs (2026-12-23) = x257e_hs with the gate of definition he0e8w5 as option hgate=<number> (default 10^-40): in P2, P3, F36 some of |
| `x530_cmp.sh` | x530_cmp.sh <chunks>: closed form (ctline.py) against the stored quadrature values, lines a, a+chunks, .. of the exports -> x530/cmp/log/<a>.log |
| `x530_list.sh` | list of the lines still to be done in closed form: <set dir suffix or -> <script> <ZSET/CTSET or -> <point dir suffix or -> <line> <kernel> <channel> <projection> |
| `x530_run.sh` | x530_run.sh <chunks>: array task a exports the lines a, a+chunks, a+2 chunks, .. of x530/list.txt -> ctx/61o20_m13o25_3o10<set>/dump/ |
| `y01b_bdry.sh` | y01b_bdry.sh (= y01_bdry.sh with x257f_hs.wls: gate of definition he0e8w5 at 10^-15, for P2, P3, F36) |
| `y01c_bdry_from.sh` | y01c_bdry_from.sh <F> <suf> <boundary file in Kfam> [hp = 100] [pg = 80] (2026-12-24): step (2) of y01_bdry.sh alone (the transport |
| `y124_bdry.sh` | y124_bdry.sh <famlist> [hp = 100] [pg = 80] [rpg = hp + 40] (2026-12-25): array task i = i-th family.  The boundary at the base point |
| `y124_transport.wls` | y124_transport (2026-12-25) = x200gch2_transport with option rho=<rpg>: row placeholders of c re-evaluated from keyval/rho (see the block "y124" below). |
| `y124b_bdry.sh` | y124b_bdry.sh (= y124_bdry.sh with y124b_transport.wls) <famlist> [hp = 100] [pg = 80] [rpg = hp + 40] (2026-12-25): array task i = i-th family.  The boundary at the base point |
| `y124b_transport.wls` | y124b_transport = y124_transport with the exact constants of the rows numericized one by one (block "y124b"). |
| `y124c_bdry.sh` | y124b_bdry.sh (= y124_bdry.sh with y124c_transport.wls) <famlist> [hp = 100] [pg = 80] [rpg = hp + 40] (2026-12-25): array task i = i-th family.  The boundary at the base point |
| `y124c_transport.wls` | y124c_transport = y124b_transport with the word evaluator gEvalV for the row words (block "y124c") and a comparison with an |
| `y124d_bdry.sh` | y124b_bdry.sh (= y124_bdry.sh with y124d_transport.wls) <famlist> [hp = 100] [pg = 80] [rpg = hp + 40] (2026-12-25): array task i = i-th family.  The boundary at the base point |
| `y124d_transport.wls` | y124d_transport = y124c_transport with the gate against the stored row values at 10^-10 (block "y124d"). |
| `y141q2_c4patch.wls` | y141q2_c4patch (2026-12-26) = the first 600 lines of x166q_bdry_reg.wls (rows and their normalization, unchanged except that the soft x hard block is the |
| `y142_bdry.sh` | y142_bdry.sh <famlist> [c4 = .hbx] [tag = hx100] [pg = 80] (2026-12-26): array task i = i-th family.  The boundary at the base point from the |
| `y142_transport.wls` | y142_transport (2026-12-26) = x200gch2_transport with the option c4=<suffix>: the step-4 file Kfam/<fam><suf>_c166q.m<suffix> is read |
| `y147_bdry.sh` | y147_bdry.sh <famlist> [tag = hy100] [rhosuf = .j2x] [hp = 100] [pg = 80] [rpg = hp + 40] (2026-12-26) = y124e_bdry.sh with y147_transport.wls: |
| `y147_j2rows.wls` | y147_j2rows (2026-12-26): the rows of keyval/rho/<fam>_sl.m that are stored as 40-digit numbers.  They are the right-hand sides of |
| `y147_transport.wls` | y147_transport (2026-12-26) = y124e_transport with the option rhosuf=<s>: the exact row expressions are read from keyval/rho/<tag><s>.m |
| `y157_bdry.sh` | y157_bdry.sh <famlist> [tag = hz100] (2026-12-26): array task i = i-th family.  The boundary at the base point with the class matrices |
| `y157b_bdry.sh` | y157b_bdry.sh = y157_bdry.sh without the option segs= (2026-12-26).  For five families (F106, F34, F37, F38, F77) the stored class |
| `y227_startvals.wls` | y227_startvals.wls (2027-01-01): starting values for the public copy: discontinuities of the master integrals of all families at s = 3, t = -1/2, s23 = 1/3 |
| `y228_tables.wls` | y228_tables.wls (2027-01-01): final results as JSON tables for the public copy.  Every value is a sum of terms |
