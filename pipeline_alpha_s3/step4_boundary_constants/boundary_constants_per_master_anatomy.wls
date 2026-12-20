(* x370h_y22 (2026-12-19, notes 244(az)) = x370c_y22 (per-master anatomy) with env X370_KFILE (group coefficients) and X370_ODIR (output dir), keys qqbar_* (diagram groups). *)
(* x166y22_bdry_reg = x166y21 + box_inverted_corner_form.m (box1 rows with G vanishing at an endpoint: inverted four-corner form, notes item 244(ac)).
   x166y21_bdry_reg (2026-12-17, notes item 244(ab)) = x166y20 + lambda = -4 type N5 (region_eikonal_soft_kite_side.m loaded after region_eikonal_soft_kite.m, as in
   x166s; recipes allch_e/eik_recipes_g4.txt = eik_recipes_g3.txt + x111i_eikrec.py output of the families censused on 2026-12-17). *)
(* x166y20_bdry_reg (2026-12-17, notes item 244(z)) = x166y19 with region_pairs_v11.m (class -1 ray specs with the hard loop translated). *)
(* x166y10_bdry_reg = x166y9 + with option factor the row shift on row placeholders (pseudo-words {"ROWB", i, o}), stamps.
   x166y9_bdry_reg = x166y8 + box1 rows on word vectors (b1RhsA through fastConvA, hooked into specRhsA).
   x166y8 = x166y7 with box_four_corner_form.m (parallel word integrals).
   x166y6_bdry_reg = x166y5 + the word-value block of x166z7 (parallel chunks, shared word table keyval/g1tab, relative check) and its
   solve block (option factor: exact c by the solve on row placeholders, canonical constants; option ncoef).  Notes item 243(a).
   x166y5_bdry_reg = x166y4 + x244d_box1c.m (corners vanishing at u = 1 mirrored), option b1only=m,m (with b1chk).
   x166y4_bdry_reg = x166y3 + Euler terms through the holo reduction (chain "1"), shards on the word-vector path specRhsA, option euchk=<m>.
   x166y3_bdry_reg = x166y2 + option only=m:cls,m:cls,... (shard mode: only these needed expensive rows).
   x166y2_bdry_reg = x166d2 + x244_box1c.m (closed-form two-mass-easy box rows) + option b1chk.
   x166d2_bdry_reg = x166y + option dump (specs of the needed expensive rows not in keyval/vcd -> keyval/dump/<fam>.m). *)
(* x166y_bdry_reg (2026-12-14, notes item 242(x)) = x166x + option shard=i/n and the deep store keyval/vcd.  Measured: the time of step 4
   is the sequential sum of the expensive rows; single rows take up to 6574 s (F28 m18, two 2fe terms whose expansions cancel to 9 words),
   and the rows are independent.  shard=i/n: the run stops after the lazy row choice (made from the stores vc4/vc/v only, so every shard
   makes the same choice), evaluates the needed expensive rows number i, i+n, ... at spv = 1 through their order (the x188 store format,
   R summed over terms) and writes keyval/vcd/<fam>_<sidx>_<sj>.m.  Without shard= the run reads keyval/vcd first: every needed
   expensive row is a store hit, and step 4 is the solve and the word values.  Wall time = setup + the slowest row. *)
(* x166x_bdry_reg (2026-12-14, notes item 242(u)) = x166w with lazy rows and word vectors also when the perturbative elimination shifted
   rows (sh > 0).  A shifted row is (W_q . rows)/eps with W constant (left null vectors of the eps^0 leading matrix), so it needs exactly
   the rows of supp W_q, closed over the elimination steps (supC); the rank-greedy choice prefers rows whose closure holds the fewest
   expensive rows, and the computed set is the closure of the cheap rows and the chosen ones (sh = 0: the x155 rule unchanged).  Its
   right-hand side is the same constant combination of word vectors, one eps order down.  x166q/w computed every row through the
   global-Expand path when sh > 0 (F36, F41, F84, F115: > 22 h). *)
(* x166w_bdry_reg (2026-12-14, notes item 242(u)) = x166r with the words evaluated by gEvalC (Taylor transport on the contour of gplNumC,
   copied unchanged from x200f_transport.wls) at precision goal 25 instead of gplNumC's Runge-Kutta ODE: over 128 step-4 runs the ODE took
   43% of the time (240702 of 557412 s) and its stored steps grow without bound at the regular singular point 0.  Without suf= it is x166q. *)
(* x166r_bdry_reg (2026-12-14, notes item 239(g)) = x166q + option suf=_slnb: step 4 on the frame of the numerator basis (families whose
   Kira-basis frame is not Fuchsian at 0, so no constants to carry).  The census (regions, eikonal recipes, kites) belongs to the Kira
   masters: rows of the replaced masters are dropped (their content differs), the other rows use the new T rows; the dotted-integral
   rows map their coefficients with A^-1 (X = gam.M_old = gam.Ainv.M_new).  Output Kfam/<fam><suf>_c166q.m. *)
(* x166q_bdry_reg (2026-12-13, notes item 230) = x166k + eps poles of the regular part of the frame equation kept in the Frobenius step
   (scaled recursion), + store keyval/vc4 first, + option rowvec; output Kfam/<F>_sl_c166q.m.
   x166k_bdry_reg = x166j with holonomic_box_values_v2.m (non-recursive U(0) check); output Kfam/<F>_sl_c166q.m.
   x166j_bdry_reg (2026-12-13, notes item 226) = x166i with the compact form: the store keyval/vc (fill_hard_region_store_compact.wls) is read before keyval/v, rows evaluated here use
   holoC, the transport coefficients G1[{"HJ", ..}] take their numbers from keyval/hj/<hid>.num.m (numerical_transport_coefficients_for_store.wls; missing ones are computed here);
   output Kfam/<F>_sl_c166q.m.
   x166i_bdry_reg = x166h + holoSeries for the hard-loop term integrals (x179b_holo.m, notes item 222); output Kfam/<F>_sl_c166q.m. *)
(* x166f_bdry_reg = x166e with box_words_fast.m. *)
(* x166e_bdry_reg = x166c + x167_b2fast.m (Expand instead of Together for constant word coefficients; notes item 203(b)). *)
(* x166c_bdry_reg = x166b + the specRhs handler chain restored after fast_region_right_hand_side.m (notes item 201). *)
(* x166b_bdry_reg = x166 + specRhsA sends every term type it does not implement ("prod", "2fe", ...) through specRhs (notes item 201). *)
(* x110h_bdry_reg = x110g_bdry_reg with region_integrals_general.m + region_three_mass_triangle.m (class -1 three-mass triangles T_A/T_B; notes item 187). *)
(* x166_bdry_reg = x165c + lambda = -4 type N4, the soft kite (region_eikonal_soft_kite.m, recipes allch_e/eik_recipes_g2.txt from x111h_eikrec.py; notes item 200). *)
(* x165_bdry_reg = x164 + x165_rayspec.m/x165_pairspec9.m (notes item 199): class -1 hard parts with three lines on the X ray (tent = Green function).
   x164_bdry_reg = x163 + x164_kitegen.m (notes item 198): a kite row for every kite master (KTREE lines, any linear trees; lazy).
   x163_bdry_reg = x162 + bubble_words_fix.m (no 0^0 in the box bubble words).
   x162_bdry_reg = x161 + local gauge work at y_b (series balance, block-substitution eigenspaces; option oldbal restores x161).
   x161_bdry_reg = x159 + right-hand sides as sparse word vectors (no global Expand; option noassoc restores x159).
   x159_bdry_reg = x158 + option cons=<n> (largest consistent row set selects the boundary constants).
   x158_bdry_reg = x157 + fast_region_right_hand_side.m (rhs series assembled order by order; option slowrhs restores x110q).
   x157_bdry_reg = x156 + option prof2 (stage timing inside t3Series for term 1 of the profiled row).
   x156_bdry_reg = x155 + option prof=<m> (timing breakdown of one expensive row).
   x155_bdry_reg = x153b + option lazy=<n> (expensive region rows only as needed for the rank, plus n checks).
   x153b: loo rank test on the exact leading matrix L0 (x153 used a numeric MatrixRank that under-counted).
   x153 (notes item 194): option loo (leave-one-out over the selected rows, numeric) to locate a wrong row.
   x150 (notes item 193): kite row for every kite family (kite_rows.m, KJ lines: K = kf Gamma(1+2eps) J).
   x149 (notes item 193): x149_pairspec8.m: several three-particle cuts -> facet-verified cuts (allch_e/trips_g.txt), specs add; kite masters listed.
   x148: one-mass hard box from the 1-fold eps-series obSeries1 (exact -i0; the closed form needs cut sides).
   x147: option sh: one-mass hard box (x147_ombox.m) when three box legs are light-like (K^2 = y -> 0).
   x146: option sh: soft x hard region rows (box_two_mass_hard_all_orders.m: two-mass-hard box at a point, all orders).
   x145: option softr: soft-collinear ratio rows (homogeneous; the hard box cancels).
   x144: every dotted integral (with or without a (-2,-2) spec) is diagnosed, k = -4 .. 1.
   x143: diagnosis of the dotted rows against the null directions.
   x142: option spl=N (perturbative elimination steps, default 3; Ke raised by N - 3).
   x141: dotted cut lines in the nested type (x141_pairspec7.m, region_nested_dots.m): rows of the dotted integrals of x138.
   x139: x139_box2me (time-like invariants, inversion at an endpoint pole).
   x138: dotted-integral rows (notes item 191; kf/<fam>X via x138_dotjob.sh).
   x137: x137_box2me (one vanishing box invariant); facet census only in the gen frame.
   x136 (2026-12-08, notes item 190): + two-mass-easy hard box (pairspec6, x136_box2me.m).
   x134 (2026-12-08, notes item 190): + numerator collinear lines (pairspec5/x134_nestnum) and the facet census regions_gc.txt.
   x131 (2026-12-08, notes item 189): gen frame balanced at y_b (integer residue shifts) and Jordan blocks; x130 + exact nilpotency.
   x110g_bdry_reg (2026-12-08, notes items 184(e), 185) = x110zf + option gen: the family frame of x120_gframe (Kfam/<fam>_sl_gframe.m:
   f = T h~, h~' = M h~, M rational in s23 and eps without negative eps powers, all n0 masters, failed blocks as flag frames).
   The residue at s23 = 0 is R(eps) = R0 + eps R1 + .. with R0 nilpotent (eps^0 parts of the flag blocks), eigenvalues lam eps.
   Bl(lam) = NullSpace[(R(eps) - lam eps)^mult] exactly in eps, columns cleared of eps denominators; semisimple case only (Jl = lam eps).
   Frobenius in eps-orders:  U_(j,m) = (j - R0)^-1 [ Sum_i Sum_p Areg_(i,p) U_(j-1-i,m-p) + Sum_(p>=1) R_p U_(j,m-p) - lam U_(j,m-1) ],
   U_(0,m) = Bl_m; Areg = M - R/s23 (Taylor in s23, series in eps).  x110zf's recursion is the case R0 = 0, R1 = Rb, M = eps A - C.
   Census keyed by S = Range[n0]: allch_e/masters_g.txt, regions_g.txt, eik_recipes_g.txt.  Output Kfam/<fam>_sl_c110g.m.
   ------------------------------------------------------------------------------------------------------------------------------ *)
(* x110zf_bdry_reg (2026-12-08, notes items 177, 178(h)) = x110ze + option tw: the twisted rational eps-form of x113_goff6/goff7
   (Kfam/<fam>_sl_geform.m: h = T h~, h~' = (eps At - C) h~, C = diag(1/2 dlog Rc)) in s23 itself (y = s23, sub = y, s' = 1,
   y_b = 0, y_p = 3/2).  Every radicand is non-zero at s23 = 0, so C is regular there: the indicial data come from eps Rb alone and
   the Frobenius recursion gets the eps^0 term -C:
     j U_(j,m) = Rb U_(j,m-1) - U_(j,m-1) J + Sum_i A_i U_(j-1-i,m-1) - Sum_i C_i U_(j-1-i,m).
   Masters M = diag(1/c) T h~.  Pinch rows (words of the untwisted form) are not available in the twisted frame (dropped).
   x110ze_bdry_reg = x110zd + the F42 m43 kite region row (region_kite_collinear.m, notes item 176): spec key "kite" -> kiteRhs.
   x110zd_bdry_reg = x110zc with a fast exact shift (Together over Q in y, reduction mod r^2 - q right after y -> y_b + z), memoized,
   one Series per entry.
   x110zc_bdry_reg = x110zb + complex threshold point (Im y_b < 0) with the monomial convention (y - y_b) s'/|s'| (notes item 175(g)).
   x110zb_bdry_reg = x110za with y_b encoded by a symbol r (r^2 = q) and conjugate rationalization (Together with Extension was too slow).
   x110za_bdry_reg = x110z with the expansions at y_b in z = y - y_b, exact over Q(y_b) (Together[..., Extension -> Automatic]):
   families whose threshold point is a quadratic irrational (F71 F72 F94 F99: y_b = 5 +- 2 Sqrt[7]); the residue at y_b stays rational.
   x110z_bdry_reg = x110y2 with region_eikonal_soft_v2.m (lambda = -4 type N2, soft theta; notes item 175).
   x110y2_bdry_reg = x110y with region_hard_box_collinear.m (relaxed corners at u = 1, analytic endpoint check).
   x110y_bdry_reg = x110x with x111_pairspec2.m + x111_box1.m (class -1 with an x-dependent hard box, two-fold engine; notes item 175).
   x110x_bdry_reg = x110w + twin rows: twin=<m>:<famB>:<mB>:<cfileB>:<lam>[,...]  (notes item 174).  Master m of this family is the same
   integral as master mB of the solved family famB (equal U, F; x111 twin search).  R_m is intrinsic, so at k = 0 (T regular at y_b):
     [T_0 B_lam c_lam]_m = [T_0 B_lam c_lam]^famB_mB (|s'|/|s'_famB|)^(lam eps);
   famB's pinch words IW[w] -> IWB[famB, w] (values carried, iwvB); the rhs is exact through eps^(K_B + lowest order of the famB row).
   x110w_bdry_reg = x110v + region_factorized_masters.m (factorized masters: one-loop x one-loop, exact lambda = -1, -2 rows; one-loop hard box).
   x110v_bdry_reg = x110u + x111_pairspec.m (several X-bubble pairs: facet-verified pairs from allch_e/pairs_S.txt, regions add).
   x110u_bdry_reg = x110t + option pinchmin: pinch rows not selected are dropped before the word values (memory: only the words of the
   selected pinch rows are evaluated; the word ODE of all pinch rows ran out of memory for F85, F87); implies pinchlast.
   x110t_bdry_reg = x110s + eikonal region rows lambda = -3, -4 (region_eikonal_soft_v1.m, recipes allch_e/eik_recipes.txt; notes item 171).
   x110s_bdry_reg = x110r + option pinchlast (region and zero rows first; pinch rows only fill the rank, the rest are checks)
   + option numsolve (words evaluated first, solve and checks in floating point).
   x110r_bdry_reg = x110q + option exclp=<i>:<j>:... (drop pinch rows i, j).
   x110q_bdry_reg = x110p + options excl=<m>:<cls>:... and nozero (diagnosis).
   x110p_bdry_reg = x110n with eps_expansion_three_fold.m and x110p_regspec.m (several forms at any endpoint powers).
   x110n_bdry_reg = x110m with eps_expansion_one_fold_endpoints.m (intT boundary finite part at singular endpoints, notes item 170).
   x110m_bdry_reg = x110l with gpl_intb.m (exact endpoint powers <= -2) and x110m_regspec.m (pfZeros).
   x110l_bdry_reg = x110k with x110l_regspec.m (several trees by default; option tf2 = old two-form route).
   x110k_bdry_reg = x110j with x110k_regspec.m (several trees, gpl3.m); option mf2: two trees by gpl3 too (cross-check of twoForm).
   x110j_bdry_reg = x110i with pinch rows to eps^(K+2) (truncated, no garbage), per-row exactness range vN (T rows Kv, pinch rows K+2,
   minus one per elimination step); only rows exact through the orders used enter the solve and the checks.
   x110i_bdry_reg = x110h with x110i_regspec.m (monomial forms).
   x110h_bdry_reg = x110g + rows truncated at their exact order Kv (no truncation garbage), rows beyond the exact range dropped,
   per-row residual printout.
   x110g_bdry_reg = x110f with eps-polynomial row arithmetic (Laurent coefficients of T rows memoized; no Series/Together on rows),
   truncated Taylor polynomial for |yp-yb|^(eps J), one-fold rhs expanded only as far as the prefactor requires (x110g_regspec.m).
   x110f_bdry_reg = x110e + perturbative elimination of a degenerate leading matrix (rows -> (W.rows)/eps), pinch to K+5, empty-row guard.
   x110e_bdry_reg = x110d with x110e_regspec.m (two linear forms, eps_expansion_two_fold.m). x110d_bdry_reg = x110c with x110d_regspec.m (hard triangles). x110c_bdry_reg = x110b_bdry_reg with x110c_regspec.m (dotted cut lines). x110b_bdry_reg (2026-12-06; step 4 production, notes items 57, 74(b), 165, 167(h,i), 168): threshold constants c, exact, order by order in eps.
   As x110_bdry_reg.wls, with:
   - region data from x110b_regspec.m (all classes per master, numerator trees); a region row (m, lam, k) is used only if k is the minimal
     integer power of master m at exponent lam in the census (x107, regions_S.txt), so that no other region contributes at that order;
   - the homogeneous threshold rows of x108 (condC, item 165): coefficients that the region census says vanish (exponent absent, or power below
     the minimum), with their Jordan (log) partners; Jordan partners of the region rows (a single region has no logs);
   - the right-hand sides are expanded far enough for the row normalization.
   h_g(y) = Sum_j U_j (y-y_b)^j |y-y_b|^(eps J) c,  j U_j - eps (Rb U_j - U_j J) = eps Sum_(i<j) A_i U_(j-1-i);  M = Ty g.
   Region row:  [Sum_i T_i[m] U_(k-i)]_lam c_lam = R_m(eps) |s'|^(lam eps) s'^k,  R_m = sin(pi a_m) K_m/(sin(2 pi eps) K_sun).
   usage: x110b_bdry_reg.wls <fam> <K> [pinch] [chk]   -> Kfam/<fam>_sl_c110.m *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; K = ToExpression[args[[2]]];
usePinch = MemberQ[args, "pinch"]; doChk = MemberQ[args, "chk"];
suf = With[{q = Select[args, StringStartsQ[#, "suf="] &]}, If[q === {}, "_sl", StringDrop[q[[1]], 4]]]; nbq = suf =!= "_sl";
exclP = With[{ex = Select[args, StringStartsQ[#, "exclp="] &]}, If[ex === {}, {}, ToExpression /@ StringSplit[StringDrop[ex[[1]], 6], ":"]]];   (* x110r: pinch rows dropped *)
Get[odir <> "eps_expansion_one_fold_endpoints.m"]; Get[odir <> "regions_leading_power.m"]; Get[odir <> "eps_expansion_two_fold.m"]; Get[odir <> "eps_expansion_three_fold.m"]; Get[odir <> "region_integrals_general.m"]; Get[odir <> "region_three_mass_triangle.m"]; Get[odir <> "region_two_mass_hard_box.m"]; Get[odir <> "bubble_box_canonical_matrix.m"]; Get[odir <> "box_two_mass_hard_all_orders.m"]; Get[odir <> "box_one_mass_all_orders.m"]; Get[odir <> "region_ray_lines_sign_fix.m"]; Get[odir <> "region_pairs_v11.m"]; Get[odir <> "region_nested_numerator.m"]; Get[odir <> "region_nested_dots.m"]; Get[odir <> "region_two_mass_easy_box.m"]; Get[odir <> "region_hard_box_collinear.m"]; Get[odir <> "box_four_corner_form.m"]; Get[odir <> "box_inverted_corner_form.m"]; okPairs = pairFile[fam, odir <> "allch_e/pairs_S.txt"]; {okTrips, okKites} = tripFile[fam, odir <> "allch_e/trips_g.txt"]; Get[odir <> "region_factorized_masters.m"]; DownValues[specRhsF] = DownValues[specRhs] /. specRhs -> specRhsF; Clear[specRhs];
Get[odir <> "region_kite_collinear.m"]; Get[odir <> "kite_rows.m"]; Get[odir <> "bubble_words_fix.m"]; Get[odir <> "box_words_fast.m"]; Get[odir <> "kite_rows_general.m"];   (* x163: 0^0 in the x126 bubble words and jets *)   (* x110ze: F42 m43 kite region (notes item 176) *)
(* x166g (2026-12-12, notes items 218, 219): region constants from the store keyval/v (x176b_fill.wls: R at Jacobian 1 through eps^K_store);
   a row's right side is R |spv|^(lam eps) spv^k.  Used when the stored order suffices and class and exponent agree; else evaluated as before. *)
shardA = With[{q = Select[args, StringStartsQ[#, "shard="] &]}, If[q === {}, None, ToExpression /@ StringSplit[StringDrop[q[[1]], 6], "/"]]];   (* x166y *)
storeHits = 0; storeMiss = 0;
storeGet[sp_, K_] := storeGet[sp, K] = If[! (KeyExistsQ[sp, "sj"] && KeyExistsQ[sp, "sidx"]) || MemberQ[args, "nostore"], None,
   With[{file = With[{nm = fam <> "_" <> StringRiffle[ToString /@ sp["sidx"], "."] <> "_" <> ToString[sp["sj"]] <> ".m"}, Which[shardA === None && FileExistsQ[odir <> "keyval/vcd/" <> nm], odir <> "keyval/vcd/" <> nm, FileExistsQ[odir <> "keyval/vc4/" <> nm], odir <> "keyval/vc4/" <> nm, FileExistsQ[odir <> "keyval/vc/" <> nm], odir <> "keyval/vc/" <> nm, True, odir <> "keyval/v/" <> nm]]},
    If[! FileExistsQ[file], storeMiss++; None, With[{v = Get[file]},
      If[v["K"] >= K && v["cls"] === sp["cls"] && Expand[v["aexp"] - sp["aexp"]] === 0 && v["idx"] === sp["sidx"], storeHits++; v["value"], storeMiss++; None]]]]];
storeRhs[v_, lam_, k_, spv_, K_] := If[v === 0, 0, With[{lo = Exponent[v, eps, Min]}, With[{r = Expand[Normal[Series[Abs[spv]^(lam eps) spv^k, {eps, 0, Max[0, K - lo]}]] v]},
     Total[Table[eps^o Coefficient[r, eps, o], {o, lo, K}]]]]];
specRhs[sp_, lam_, k_, spv_, K_] := With[{v = storeGet[KeyTake[sp, {"sj", "sidx", "cls", "aexp"}], K]}, storeRhs[v, lam, k, spv, K]] /; storeGet[KeyTake[sp, {"sj", "sidx", "cls", "aexp"}], K] =!= None;
specRhs[sp_, lam_, k_, spv_, K_] := If[KeyExistsQ[sp, "kiteS"], kiteRhsG[lam, k, spv, K, sp["ksgn"], sp["kiteS"]], If[KeyExistsQ[sp, "kite"], kiteRhs[lam, k, spv, K, Lookup[sp, "kfac", -4]], If[KeyExistsQ[sp, "twinRhs"], With[{r = Expand[sp["twinRhs"]]}, Total[Table[eps^o Coefficient[r, eps, o], {o, Exponent[r, eps, Min], K}]]],
   specRhsF[sp, lam, k, spv, K]]]]; Get[odir <> "region_eikonal_soft_v2.m"]; Get[odir <> "region_eikonal_soft_kite.m"]; Get[odir <> "region_eikonal_soft_kite_side.m"]; Get[odir <> "region_eikonal_inner_pole.m"]; Get[odir <> "region_nested_two_trees.m"]; tfTwo = MemberQ[args, "tf2"]; DownValues[specRhsSlow] = DownValues[specRhsF] /. specRhsF -> specRhsSlow; If[! MemberQ[args, "slowrhs"], Get[odir <> "fast_region_right_hand_side.m"];
  (* x166c: x158 replaced specRhsF as a whole and so dropped the "2fe" (x111_box1b) and "prod" (x111_factspec) wrappers; its fast function
     is the BASE of that chain (same term types as x110q's specRhs): install it as specRhsB0 and rebuild specRhsF from the saved chain *)
  DownValues[specRhsB0] = DownValues[specRhsF] /. specRhsF -> specRhsB0; DownValues[specRhsF] = DownValues[specRhsSlow] /. specRhsSlow -> specRhsF];   (* x158: order-by-order assembly of the rhs series *)
(* x166i (notes item 222): triangle and two-mass-hard box term integrals from the transport-matrix evaluator (x179b_holo.m) *)
Get[odir <> "holonomic_box_values_v2.m"]; Get[odir <> "transport_coefficients_numerical.m"]; holoN = 0;
DownValues[t3SeriesRaw] = DownValues[t3Series] /. t3Series -> t3SeriesRaw; Clear[t3Series];
t3Series[a_, al_, b_, be_, rho_, facs_, key_, kk_] := If[MemberQ[{"u", "v"}, key] || hoBoxQ[key], holoN++; holoC[a, al, b, be, rho, facs, key, kk], t3SeriesRaw[a, al, b, be, rho, facs, key, kk]];
(* x166y4 (notes item 242(ae)): Euler terms through the holo reduction with the trivial chain "1" (Psi = 1, N = 0): exact forms lower
   t^a (1-t)^b R to simple poles, T = Sum_s c_s(eps) HJ_s; the basis integrals HJ_s of one twist (al, be, facs) are shared by every term,
   row and family with that twist.  Fallback eulerSeries: symbolic letters, al = 0 or be = 0 (holo throws), non-integer endpoint powers. *)
hoN["1"] := {{<||>}}; hoPsi0["1", k_] := {Boole[k == 0]};
hoPutDef[h_] := With[{f = odir <> "keyval/hj/" <> h <> ".def.m"}, If[! FileExistsQ[f],
    With[{tmp = f <> ".tmp" <> ToString[$ProcessID]}, Put[hoDefs[h], tmp]; RenameFile[tmp, f, OverwriteTarget -> True]]]];
eulRaw[eu_, kin_] := eulerSeries[eu[[1]], eu[[2]], eu[[3]], eu[[4]], eu[[5]], eu[[6]], kin];
eulTop[eu_, kin_] := If[MemberQ[args, "noeuh"] || ! FreeQ[eu, uu] || ! IntegerQ[eu[[1]]] || ! IntegerQ[eu[[3]]], eulRaw[eu, kin],
   With[{r = Catch[holoC[eu[[1]], eu[[2]], eu[[3]], eu[[4]], eu[[5]], eu[[6]], "1", kin]]},
    If[StringQ[r], eulRaw[eu, kin], hoPutDef[hoId["1", eu[[2]], eu[[4]], eu[[6]]]]; r]]];
hjTab = <||>;
hjVals[gs_List] := Module[{byh = GroupBy[gs, #[[1, 2]] &]},
   KeyValueMap[Function[{h, l}, Module[{file = odir <> "keyval/hj/" <> h <> ".num.m", miss},
       If[! KeyExistsQ[hjTab, h], hjTab[h] = If[FileExistsQ[file], Get[file], <||>]];
       miss = Select[l, ! KeyExistsQ[hjTab[h], Rest[Rest[#[[1]]]]] &];
       If[miss =!= {}, With[{def = If[KeyExistsQ[hoDefs, h], hoDefs[h], Get[odir <> "keyval/hj/" <> h <> ".def.m"]], poles = Union[miss[[All, 1, 3]]], kn = Max[miss[[All, 1, 5]]]},
         hjTab[h] = Join[hjTab[h], hjNum[def, poles, kn]]; stamp["   transport ", h, ": ", Length[poles], " poles computed here, orders 0..", kn]]]]], byh];
   Association[Table[g -> hjTab[g[[1, 2]]][Rest[Rest[g[[1]]]]], {g, gs}]]];
twisted = MemberQ[args, "tw"]; gen = MemberQ[args, "gen"]; If[gen, twisted = True];
b0 = Get[odir <> "Kfam/" <> fam <> suf <> "_b0.m"]; dsc = Get[odir <> "Kfam/" <> fam <> suf <> "_disc.m"];
msOld = If[nbq, Get[odir <> "Kfam/" <> fam <> "_sl_b0.m"]["Masters"], b0["Masters"]];
If[nbq, AinvY = Get[odir <> "Kfam/" <> fam <> "_sl_nb.m"]["Ainv"] /. s23 -> y; If[Length[msOld] =!= Length[b0["Masters"]], Print["master lists differ in length"]; Exit[2]]];
replIdx = Select[Range[Length[msOld]], msOld[[#]] =!= b0["Masters"][[#]] &];
If[nbq, stamp["numerator basis ", suf, ": replaced masters ", replIdx, " (their census rows are dropped)"]];
If[gen, Module[{g = Get[odir <> "Kfam/" <> fam <> suf <> "_gframe.m"]},
   If[g["pole0"] > 1, Print["general frame not Fuchsian at s23 = 0"]; Exit[2]];
   A = g["M"] /. s23 -> y; sub = y; R = None; S = g["S"]; n = Length[A]; Cy = ConstantArray[0, n];
   Tg = g["T"] /. s23 -> y; e = <|"Masters" -> b0["Masters"]|>;
   If[usePinch, Print["pinch rows not available in the general frame: dropped"]; usePinch = False]],
 If[twisted, Module[{g = Get[odir <> "Kfam/" <> fam <> "_sl_geform.m"]},
   If[g["At"] === None, Print["geform: no eps-form"]; Exit[2]];
   A = g["At"] /. s23 -> y; Cy = Together[D[g["Rc"], s23]/(2 g["Rc"])] /. s23 -> y; sub = y; R = None; S = g["S"]; n = Length[A];
   Tg = g["T"] /. s23 -> y; e = <|"Masters" -> b0["Masters"]|>;
   If[! FreeQ[Quiet[Cy /. y -> 0], ComplexInfinity | Indeterminate], Print["a radicand vanishes at s23 = 0"]; Exit[2]];
   If[usePinch, Print["pinch rows not available in the twisted frame: dropped"]; usePinch = False]],
  e = Get[odir <> "Kfam/" <> fam <> "_sl_eformv.m"]; A = e["A"]; sub = e["sub"]; R = e["R"]; S = e["S"]; n = Length[A]; Cy = ConstantArray[0, n]]];
blocks = Get[odir <> "Kfam/" <> fam <> suf <> "_blocks.m"]["Blocks"]; ms = b0["Masters"][[S]]; fl = Get[odir <> "allch_e/families.m"][fam];
Ty = If[twisted, Together[DiagonalMatrix[1/b0["c"][[S]]] . Tg], Together[DiagonalMatrix[1/b0["c"][[S]]] . (e["Tdiag"][[S, S]] /. s23 -> sub) . e["Tglob"]]];
lines = StringSplit /@ Join @@ (Import[odir <> "allch_e/" <> #, "Lines"] & /@ {"regions_all1.txt", "regions_new2.txt", "regions_cen4.txt"});   (* x110zf: + census of the 55 newer families *)
blk = Association[Cases[lines, {"BLK", fam, b_, _, ex_} :> (ToExpression[b] -> Union[Round[ToExpression /@ StringSplit[ex, ","]]])]];
popB = Flatten[Cases[lines, {"POP", fam, p_} :> ToExpression /@ StringSplit[p, ","]]];
popEx = DeleteCases[Union[Flatten[Lookup[blk, popB, {}]]], 0];
(* x110zf: in the twisted frame the per-master census is keyed by the geform S (x111_masters_tw + x107b_regions), content-checked *)
If[twisted, Module[{mt = Cases[StringSplit /@ Import[odir <> "allch_e/" <> If[gen, "masters_g.txt", "masters_tw.txt"], "Lines"], {fam, i_, a_} :> {ToExpression[i], a}]},
   If[mt === {} || AnyTrue[mt, #[[2]] =!= StringRiffle[ToString /@ (List @@ msOld[[S]][[#[[1]]]]), ","] &],
    Print["masters_tw.txt missing or not keyed by the current geform S"]; Exit[5]]]];
regS = Association[Cases[StringSplit /@ Import[odir <> "allch_e/" <> If[gen, "regions_g.txt", If[twisted, "regions_tw.txt", "regions_S.txt"]], "Lines"], {"REG", fam, i_, pr_, fl___} :>
     (ToExpression[i] -> {Association[(Rule @@ Round[ToExpression[StringSplit[#, ":"]]]) & /@ StringSplit[pr, ","]], {fl} === {"NUM"}})]];
If[nbq, regS = KeyDrop[regS, replIdx]];   (* x166r: no census for the replaced masters *)
(* x134: every facet per eps-part (x107c census); a NUM master with ONE facet at eps-part lam: its region row is exact at the spec's k >= census k *)
regC = If[gen && FileExistsQ[odir <> "allch_e/regions_gc.txt"], Association[Cases[StringSplit /@ Import[odir <> "allch_e/regions_gc.txt", "Lines"],
     {"REGC", fam, i_, pr_ /; StringContainsQ[pr, ":"], ___} :> (ToExpression[i] -> Association[(Round[ToExpression[#[[1]]]] -> ToExpression /@ StringSplit[#[[2]], "/"]) & /@
        (StringSplit[#, ":"] & /@ StringSplit[pr, ","])])]], <||>];
numOK[m_, lam_, k_] := TrueQ[regS[m][[2]]] && KeyExistsQ[regC, m] && KeyExistsQ[regC[m], lam] && Length[regC[m][lam]] == 1 && k >= regS[m][[1]][lam];
idxFull = dsc["Idx"][[S]];
blkOf = Table[FirstPosition[blocks, l_List /; MemberQ[l, idxFull[[i]]], {0}, {1}][[1]], {i, n}];
Em = Table[If[KeyExistsQ[regS, i], Keys[regS[i][[1]]], Lookup[blk, blkOf[[i]], None]], {i, n}];
nMin = Table[If[KeyExistsQ[regS, i] && ! regS[i][[2]], regS[i][[1]], <||>], {i, n}];
If[R === None, rho[_] := 1, s0 = Limit[sub, y -> Infinity]; k0 = Sqrt[R /. s23 -> s0]; rho[yv_] := k0 + yv ((sub /. y -> yv) - s0)];
pre[sv_] := Select[y /. Solve[Numerator[Together[sub - sv]] == 0, y], Im[N[#]] == 0 && N[rho[#]] > 0 &];
(* x110zc: no real threshold point (root branch point inside 0 < s23 < 3/2, F68 F45): the complex root with Im < 0; the formal
   monomial |y - y_b| of the rows means (y - y_b) s'/|s'| (real positive on the physical path), so the rows keep |s'|^(lam eps) s'^k *)
yb = If[pre[0] =!= {}, First[pre[0]], First[Select[y /. Solve[Numerator[Together[sub]] == 0, y], Im[N[#]] < 0 &]]]; yp = First[pre[3/2]]; spv = Together[D[sub, y] /. y -> yb, Extension -> Automatic];
(* x110zb: y_b = a + b Sqrt[q] encoded by a symbol r (r^2 = q): reduce mod r^2 - q, rationalize denominators by the conjugate r -> -r;
   coefficients a + b r vanish iff a = b = 0, so orders in z are exact; r -> Sqrt[q] only after the Taylor coefficients *)
radq = Union[Cases[{yb}, Power[q_Integer, 1/2] :> q, Infinity]]; If[Length[radq] > 1, Print["more than one radical in y_b"]; Exit[2]];
ybr = If[radq === {}, yb, yb /. Sqrt[radq[[1]]] -> r];
red[p_] := If[radq === {}, Expand[p], PolynomialRemainder[Expand[p], r^2 - radq[[1]], r]];
back[x_] := If[radq === {}, x, Expand[x /. r -> Sqrt[radq[[1]]]]];
tz[x_] := tz[x] = Module[{t = Together[x], nu, de, dc}, nu = red[Numerator[t] /. y -> ybr + z]; de = red[Denominator[t] /. y -> ybr + z];
    dc = de /. r -> -r; Together[red[nu dc]/red[de dc]]];   (* x110zd: Together over Q in y first, reduce right after the shift, memoized; denominator r-free *)
serz[x_, hi_] := serz[x, hi] = Series[tz[x], {z, 0, hi}];
sco[x_, hi_, i_] := With[{sr = serz[x, hi]}, If[Head[sr] === SeriesData, SeriesCoefficient[sr, i], SeriesCoefficient[sr, {z, 0, i}]]];   (* non-series (0, polynomial) safe *)
If[! MemberQ[{Integer, Rational}, Head[yb]], Print["note: algebraic threshold point ", InputForm[yb]]];
Rb = Map[Together[back[red[Together[tz[(y - ybr) #]] /. z -> 0]]] &, A, {2}];
(* x131: gen frame, residue eigenvalues mu + lam eps with integer mu != 0 (frame not normalized at y_b): rank-one balances g = B g',
   B = 1 + (c - 1) P, P = u v^T (v.u = 1).  mu > 0: v left eigenvector of Rb, c = y - y_b (mu -> mu - 1); mu < 0: u right eigenvector, c = 1/(y - y_b)
   (mu -> mu + 1).  A' = B^-1 A B - B^-1 B' = A + (c-1) (A u) v^T + (1/c - 1) u (v^T A) + (1/c - 1)(c - 1) (v^T A u) u v^T - (c'/c) P;  Ty' = Ty B.
   B (product) is stored as "Bal": the constants c refer to g'. *)
(* x162 (notes item 196): the gauge work at y_b is local; A(y) and Ty(y) are never transformed.
   (i) Moser balance on the Laurent series at y_b, z = y - y_b, P = u v^T (v.u = 1), Q = 1 - P:
     c = z   (mu > 0): A'_i = Q A_i Q + P A_i P + Q A_(i-1) P + P A_(i+1) Q - delta_(i,-1) P,  T'_i = T_i Q + T_(i-1) P;
     c = 1/z (mu < 0): A'_i = Q A_i Q + P A_i P + Q A_(i+1) P + P A_(i-1) Q + delta_(i,-1) P,  T'_i = T_i Q + T_(i+1) P;
     (B = Q + c P, B^-1 = Q + P/c, B^-1 B' = +-P/z; the z^-2 terms P A_-1 Q and Q A_-1 P vanish by the eigenvector choice).
     Only the coefficients the Frobenius step uses are formed: A'_i for i <= jmax, T'_i for -p <= i <= kc.
   (ii) Generalized eigenvectors of the residue M by forward substitution over the strongly connected components of its
     pattern (topological order: M block lower triangular).  Invariant: M V = V J, J upper triangular, eigenvalue lam.
     Block D without lam: (lam - D) y_c = C v_c - Sum_(c'<c) J_(c'c) y_c'.  Block D with lam (nested generalized kernel Z,
     D Z = Z Jk): new vectors (0; z_j) go first; old ones solve (lam - D) y_c + Z K_c = C v_c - Sum_(c'<c) J_(c'c) y_c'
     (consistent: range(lam - D) + span Z is the whole block space); J -> {{Jk, K}, {0, J}}.  V[[1]] is a true eigenvector. *)
ser = gen && radq === {} && ! MemberQ[args, "oldbal"];
addM[X_, D_] := MapThread[If[#2 === 0, #1, Together[#1 + #2]] &, {X, D}, 2];
sccBlocks[M_] := Module[{nn = Length[M], ed, comps, cid, ced},
   ed = Flatten[Table[If[i != j && M[[i, j]] =!= 0, DirectedEdge[j, i], Nothing], {i, nn}, {j, nn}]];   (* j -> i: row i depends on column j *)
   comps = ConnectedComponents[Graph[Range[nn], ed]]; cid = ConstantArray[0, nn]; Do[cid[[comps[[c]]]] = c, {c, Length[comps]}];
   ced = Union[Cases[ed, DirectedEdge[a_, b_] /; cid[[a]] != cid[[b]] :> DirectedEdge[cid[[a]], cid[[b]]]]];
   Sort /@ comps[[TopologicalSort[Graph[Range[Length[comps]], ced]]]]];
geig[M_, lam_, code_, bl_] := Module[{nn = Length[M], V = {}, J = {}, proc = {}, nv, Dk, s, ak, C, Lm, ys, Kc, Z, Zc, Jk, sol, rhs, it},
   Do[s = Length[blk]; Dk = M[[blk, blk]]; nv = Length[V];
    ak = Count[Round[1000 Eigenvalues[N[Dk /. eps -> 1/1000, 40]]], code];
    C = If[proc === {}, {}, M[[blk, proc]]];
    rhs[c_, yl_] := Map[Together, C . V[[c, proc]] - Sum[J[[c2, c]] yl[[c2]], {c2, 1, c - 1}]];
    If[ak == 0,
     If[nv > 0, Lm = lam IdentityMatrix[s] - Dk; ys = {};
      Do[AppendTo[ys, Map[Together, LinearSolve[Lm, rhs[c, ys]]]], {c, nv}]; Do[V[[c, blk]] = ys[[c]], {c, nv}]],
     Lm = Dk - lam IdentityMatrix[s]; Z = Map[Together, NullSpace[Lm]]; it = 0;
     While[Length[Z] < ak && it < ak, it++; With[{xs = Map[Together, NullSpace[Join[Lm, -Transpose[Z], 2]][[All, 1 ;; s]]]},
        Do[If[Length[Z] < ak && MatrixRank[Append[Z, x]] > Length[Z], AppendTo[Z, x]], {x, xs}]]];
     If[Length[Z] != ak, Print["geig: block kernel dimension ", Length[Z], " != multiplicity ", ak]; Exit[2]];
     Zc = Transpose[Z]; Jk = Together[LinearSolve[Transpose[Zc] . Zc, Transpose[Zc] . Dk . Zc]];
     ys = {}; Kc = {};
     Do[sol = LinearSolve[Join[-Lm, Zc, 2], rhs[c, ys]]; AppendTo[ys, Map[Together, sol[[1 ;; s]]]]; AppendTo[Kc, Map[Together, sol[[s + 1 ;;]]]], {c, nv}];
     Do[V[[c, blk]] = ys[[c]], {c, nv}];
     V = Join[Table[ReplacePart[ConstantArray[0, nn], Thread[blk -> Z[[j]]]], {j, ak}], V];
     J = If[nv == 0, Jk, ArrayFlatten[{{Jk, Transpose[Kc]}, {0, J}}]]];
    proc = Join[proc, blk], {blk, bl}];
   {V, J}];
(* Laurent coefficients at y_b, on demand; aco0[i] (i >= -1) of A, tco0[i] (i >= -p0) of Ty; aS, tS after the first s balance steps *)
bstep = {};
val0[x_] := If[x === 0, Infinity, With[{t = tz[x]}, Exponent[Numerator[t], z, Min] - Exponent[Expand[Denominator[t]], z, Min]]];
If[ser, zA = ConstantArray[0, {n, n}]; zT = ConstantArray[0, Dimensions[Ty]]; p0 = Max[0, -Min[Append[Flatten[Map[val0, Ty, {2}]], 0]]];
  aHi = -2; tHi = -p0 - 1];
aco0[i_] := (If[i > aHi, aHi = i + 4; aTab = Table[Map[If[# === 0, 0, Together[sco[#, aHi, j]]] &, A, {2}], {j, -1, aHi}]]; aTab[[i + 2]]);
tco0[i_] := If[i < -p0, zT, (If[i > tHi, tHi = i + 4; tTab = Table[Map[If[# === 0, 0, Together[sco[#, tHi, j]]] &, Ty, {2}], {j, -p0, tHi}]]; tTab[[i + p0 + 1]])];
aS[s_, i_] := aS[s, i] = If[i < -1, zA, If[s == 0, aco0[i], With[{t = bstep[[s, 1]], u = bstep[[s, 2]], v = bstep[[s, 3]]},
     Module[{X = aS[s - 1, i], Y, Zm, Xu, vX, Yu, vZ},
      Y = aS[s - 1, If[t == 1, i - 1, i + 1]]; Zm = aS[s - 1, If[t == 1, i + 1, i - 1]];
      Xu = X . u; vX = v . X; Yu = Y . u; vZ = v . Zm;
      addM[X, -Outer[Times, u, vX] - Outer[Times, Xu, v] + 2 Together[v . Xu] Outer[Times, u, v] + Outer[Times, Yu - Together[v . Yu] u, v] +
        Outer[Times, u, vZ - Together[vZ . u] v] + If[i == -1, If[t == 1, -1, 1] Outer[Times, u, v], 0]]]]]];
tS[s_, i_] := tS[s, i] = If[s == 0, tco0[i], If[i < -p0 - s, zT, With[{t = bstep[[s, 1]], u = bstep[[s, 2]], v = bstep[[s, 3]]},
     addM[tS[s - 1, i], Outer[Times, tS[s - 1, If[t == 1, i - 1, i + 1]] . u - tS[s - 1, i] . u, v]]]]];
Bacc = IdentityMatrix[n];
If[ser, Module[{ev, mus, it = 0, pk, mu, la, vv, uu, kk, c, gv, bl},
   nz[w_] := SelectFirst[Range[n], NumericQ[w[[#]]] && w[[#]] != 0 &, SelectFirst[Range[n], Together[w[[#]]] =!= 0 &]];
   While[True,
    ev = Round[1000 Eigenvalues[N[Rb /. eps -> 1/1000, 40]]]; mus = Round[ev/1000];
    If[AllTrue[mus, # == 0 &], Break[]]; If[it >= 60, Print["balance: no convergence ", InputForm[Union[mus]]]; Exit[2]]; it++;
    pk = First[Ordering[-Abs[mus], 1]]; mu = mus[[pk]]; la = ev[[pk]] - 1000 mu; bl = sccBlocks[Rb];
    If[mu > 0, gv = geig[Transpose[Rb], mu + la eps, ev[[pk]], Reverse[bl]][[1]]; If[gv === {}, Print["balance: no left eigenvector"]; Exit[2]];
     vv = Together[gv[[1]]]; kk = nz[vv]; vv = Together[vv/vv[[kk]]]; uu = UnitVector[n, kk]; c = y - yb,
     gv = geig[Rb, mu + la eps, ev[[pk]], bl][[1]]; If[gv === {}, Print["balance: no right eigenvector"]; Exit[2]];
     uu = Together[gv[[1]]]; kk = nz[uu]; uu = Together[uu/uu[[kk]]]; vv = UnitVector[n, kk]; c = 1/(y - yb)];
    AppendTo[bstep, {If[mu > 0, 1, 2], uu, vv}];
    Bacc = addM[Bacc, (c - 1) Outer[Times, Bacc . uu, vv]];
    Rb = aS[Length[bstep], -1];];
   stamp["x162 balance at y_b on the Laurent series: ", it, " rank-one steps; SCC blocks of the residue ", Length[sccBlocks[Rb]], ", largest ", Max[Length /@ sccBlocks[Rb]]]]];
If[gen && ! ser, Module[{ev, mus, it = 0, pk, mu, la, Mx, vv, uu, kk, c, Au, vA, sAu, nz},
   nz[w_] := SelectFirst[Range[n], NumericQ[w[[#]]] && w[[#]] != 0 &, SelectFirst[Range[n], Together[w[[#]]] =!= 0 &]];
   While[True,
    ev = Round[1000 Eigenvalues[N[Rb /. eps -> 1/1000, 40]]]; mus = Round[ev/1000];
    If[AllTrue[mus, # == 0 &], Break[]]; If[it >= 60, Print["balance: no convergence ", InputForm[Union[mus]]]; Exit[2]]; it++;
    pk = First[Ordering[-Abs[mus], 1]]; mu = mus[[pk]]; la = ev[[pk]] - 1000 mu; Mx = Rb - (mu + la eps) IdentityMatrix[n];
    If[mu > 0, vv = NullSpace[Transpose[Mx]]; If[vv === {}, Print["balance: eigenvalue not mu + lam eps"]; Exit[2]]; vv = Together[First[vv]]; kk = nz[vv]; vv = Together[vv/vv[[kk]]]; uu = UnitVector[n, kk]; c = y - yb,
     uu = NullSpace[Mx]; If[uu === {}, Print["balance: eigenvalue not mu + lam eps"]; Exit[2]]; uu = Together[First[uu]]; kk = nz[uu]; uu = Together[uu/uu[[kk]]]; vv = UnitVector[n, kk]; c = 1/(y - yb)];
    Au = Together[A . uu]; vA = Together[vv . A]; sAu = Together[vv . Au];
    A = Together[A + (c - 1) Outer[Times, Au, vv] + (1/c - 1) Outer[Times, uu, vA] + Together[(1/c - 1) (c - 1) sAu] Outer[Times, uu, vv] -
        Together[D[c, y]/c] Outer[Times, uu, vv]];
    Ty = Together[Ty + (c - 1) Outer[Times, Ty . uu, vv]]; Bacc = Together[Bacc + (c - 1) Outer[Times, Bacc . uu, vv]];
    Rb = Map[Together[back[red[Together[tz[(y - ybr) #]] /. z -> 0]]] &, A, {2}]];
   stamp["x131 balance at y_b: ", it, " rank-one steps"]]];
evR = If[gen, Round[1000 Eigenvalues[N[Rb /. eps -> 1/1000, 40]]], Round[Eigenvalues[N[Rb, 30]]]];
If[gen && Max[Abs[If[gen, 1000 Eigenvalues[N[Rb /. eps -> 1/1000, 40]], {0}] - evR]] > 10^-6, Print["residue eigenvalues are not lam eps"]; Exit[2]];
lams = Select[popEx, MemberQ[evR, #] &];
If[gen,
  genEig[l_] := Module[{Mx = Rb - l eps IdentityMatrix[n], K, it = 0, xs},   (* ker (Rb - l eps)^k, grown until dim = multiplicity *)
    K = Together[NullSpace[Mx]];
    While[Length[K] < Count[evR, l] && it < Count[evR, l], it++;
     xs = Together[NullSpace[Join[Mx, -Transpose[K], 2]][[All, 1 ;; n]]];
     K = Together[DeleteCases[RowReduce[xs], r_ /; AllTrue[r, # === 0 &]]]];
    K];
  If[ser, Module[{bl = sccBlocks[Rb], gv, al},
    Bl = <||>; JlE = <||>;
    Do[gv = geig[Rb, l eps, l, bl]; al = Map[PolynomialLCM @@ Denominator[Together[#]] &, gv[[1]]];   (* columns scaled to polynomials, as before *)
     Bl[l] = Transpose[Table[Expand[Together[al[[c]] gv[[1, c]]]], {c, Length[al]}]];
     JlE[l] = Table[Together[gv[[2, a, b]] al[[b]]/al[[a]]], {a, Length[al]}, {b, Length[al]}], {l, lams}];
    If[! AllTrue[lams, Length[Bl[#]] == n && Length[First[Bl[#]]] == Count[evR, #] &], Print["general frame: generalized eigenspace dimension mismatch"]; Exit[2]];
    If[Max[Table[Max[Abs[N[(Rb . Bl[l] - Bl[l] . JlE[l]) /. eps -> 3/17, 30]]], {l, lams}]] > 10^-20, Print["geig: Rb Bl != Bl JlE"]; Exit[2]];
    stamp["x162 generalized eigenspaces by block substitution (", Length[bl], " SCC blocks, largest ", Max[Length /@ bl], ")"]],
   Bl = Association[Table[l -> Transpose[Map[Function[v, With[{t = Together[v]}, Expand[t PolynomialLCM @@ Denominator[t]]]], genEig[l]]], {l, lams}]];
   If[! AllTrue[lams, Length[First[Bl[#]]] == Count[evR, #] &], Print["general frame: generalized eigenspace dimension mismatch"]; Exit[2]];
   JlE = Association[Table[l -> Together[LinearSolve[Transpose[Bl[l]] . Bl[l], Transpose[Bl[l]] . Rb . Bl[l]]], {l, lams}]]];
  NlE = Association[Table[l -> Together[JlE[l] - l eps IdentityMatrix[Length[JlE[l]]]], {l, lams}]];
  jordG = ! AllTrue[lams, AllTrue[Flatten[NlE[#]], # === 0 &] &];
  stamp["x131 gen residue: Jordan blocks ", jordG, If[jordG, Table[l -> MatrixRank[NlE[l] /. eps -> 1/1000], {l, lams}], ""]];
  Jl = Association[Table[l -> l IdentityMatrix[Length[JlE[l]]], {l, lams}]],   (* x133: JlE (x131/x132 had Jl undefined here) *)   (* Jl in units of eps, as in x110zf *)
 Bl = Association[Table[l -> Transpose[NullSpace[MatrixPower[Rb - l IdentityMatrix[n], Count[evR, l]]]], {l, lams}]];
 Jl = Association[Table[l -> LinearSolve[Transpose[Bl[l]] . Bl[l], Transpose[Bl[l]] . Rb . Bl[l]], {l, lams}]]];
dl = Length[First[Bl[#]]] & /@ lams; d = Total[dl]; off = Association[Thread[lams -> Most[Prepend[Accumulate[dl], 0]]]];
stamp[fam, ": ", n, " masters; populated ", Thread[lams -> dl], " (d = ", d, "); semisimple ", Table[Jl[l] === l IdentityMatrix[Length[Jl[l]]], {l, lams}],
  "; y_b = ", InputForm[yb], ", s23'(y_b) = ", InputForm[spv]];
(* exact region specs; a row (m, lam, k) only at the census minimum k *)
specL = {}; refused = {};
eikS = eikSpecsFam[fam, odir <> "allch_e/" <> If[gen, "eik_recipes_g4.txt", If[twisted, "eik_recipes_tw.txt", "eik_recipes.txt"]]];   (* x110zf: twisted masters: x111e_eikrec *)
If[twisted, Module[{all = Flatten[Values[eikS], 1], mstr},   (* x110zf: recipes re-keyed by master content (they are indexed by the x99v S) *)
   mstr[m_] := StringRiffle[ToString /@ (List @@ b0["Masters"][[S]][[m]]), ","];
   eikS = Association[Table[With[{r = Select[all, #[[1]] === mstr[m] &]}, If[r === {}, Nothing, m -> r]], {m, n}]]]];
eikOf[m_] := If[! KeyExistsQ[eikS, m], {}, Select[Table[If[r[[1]] =!= StringRiffle[ToString /@ (List @@ ms[[m]]), ","], Print["eikonal recipe index mismatch at m = ", m]; Exit[5]];
      r[[2]], {r, eikS[m]}], AssociationQ]];
kjA = kjFile[fam, odir <> "allch_e/trips_g.txt"];   (* x150: one kite row per kite family (kite_rows.m) *)
ktA = If[FileExistsQ[odir <> "allch_e/kitetrees_g.txt"], ktFile[fam, odir <> "allch_e/kitetrees_g.txt"], <||>];   (* x164: every kite master (item 198) *)
kiteOf[m_] := Which[KeyExistsQ[kjA, List @@ ms[[m]]], {<|"cls" -> "-2", "aexp" -> -1 - 2 eps, "terms" -> {}, "kite" -> True, "kfac" -> kjA[List @@ ms[[m]]]|>},
   KeyExistsQ[ktA, List @@ ms[[m]]], {<|"cls" -> "-2", "aexp" -> -1 - 2 eps, "terms" -> {}, "kiteS" -> ktA[List @@ ms[[m]]][[2]], "ksgn" -> ktA[List @@ ms[[m]]][[1]]|>}, True, {}];
Do[If[KeyExistsQ[eikS, m] && MemberQ[eikS[m][[All, 2]], None], AppendTo[refused, {m, "eikonal spec refused"}]], {m, n}];
rayMs = {};
Do[If[KeyExistsQ[regS, m], Module[{sps = Join[With[{rl0 = Length[rayChkL]}, With[{r0 = Quiet[regionSpecs[fl, List @@ ms[[m]]]]}, With[{rayM = Length[rayChkL] > rl0},   (* x166y19: ray specs (x165c) bypass the value store *)
       If[rayM, AppendTo[rayMs, m]]; Table[If[rayM && r0[[j]]["cls"] === "-1", Append[r0[[j]], "ray" -> True], Append[r0[[j]], {"sj" -> j, "sidx" -> List @@ ms[[m]]}]], {j, Length[r0]}]]]], eikOf[m], kiteOf[m]]},   (* x166g: tags for the value store *)
    If[sps === {}, AppendTo[refused, {m, Union[whyNone]}]];
    Do[With[{lam = Switch[sp["cls"], "-1", -1, "-3", -3, "-4", -4, _, -2]}, With[{k = Round[(sp["aexp"] - lam eps) /. eps -> 0]},
        Which[! MemberQ[lams, lam] || ! KeyExistsQ[regS[m][[1]], lam], Null,
         regS[m][[1]][lam] =!= k && ! numOK[m, lam, k], AppendTo[refused, {m, "class " <> sp["cls"] <> " at k = " <> ToString[k] <> ", census minimum " <> ToString[regS[m][[1]][lam]]}],
         True, AppendTo[specL, Append[sp, {"m" -> m, "lam" -> lam, "k" -> k}]]]]], {sp, sps}]]], {m, n}];
stamp["exact region rows: ", Length[specL], " (masters ", Length[Union[#["m"] & /@ specL]], " of ", Length[regS], " with census data): ",
  InputForm[{#["m"], #["cls"], #["k"], Length[#["terms"]]} & /@ specL]];
Print["   refused: ", InputForm[refused]];
If[doChk, Do[With[{num = Quiet[regionLP[fl, List @@ ms[[sp["m"]]], -3/10]], sv = specNum[sp, -3/10]},
    Print["   spec check m = ", sp["m"], " ", sp["cls"], ": exact spec ", N[sv, 12], "; x109 ", InputForm[N[Select[num, #[[1]] === StringTake[sp["cls"], 2] &][[All, 3]], 12]]]], {sp, specL}]];
(* Laurent data of Ty at y_b and Frobenius U_j as eps-series *)
val[x_] := If[x === 0, Infinity, With[{t = tz[x]}, If[red[Numerator[t]] === 0, Infinity, Exponent[red[Numerator[t]], z, Min] - Exponent[Expand[Denominator[t]], z, Min]]]];
(* x138 (notes item 191): rows of dotted integrals X = Sum_a gam_a(y) M_a (IBP on the slice: kf/<fam>X/K_dot_sl.txt, x138_dotjob.sh)
   at (lam, k) = (-2, -2), where the nested region alone is leading (dots on lines with r = 0 in the nested and r = 2 in the factorized region).
   Masters outside the disc subsystem have no y^(lam eps) part, lam != 0: they drop from these rows. *)
dotD = {}; dotAll = {}; dotNeed = 0;
If[gen && FileExistsQ[odir <> "kf/" <> fam <> "X/K_dot_sl.txt"], Module[{xs, kms, dv, ext},
   xs = ToExpression["{" <> # <> "}"] & /@ StringCases[Import[odir <> "kf/" <> fam <> "X/dot.eqns", "Text"], fam <> "[" ~~ x : Shortest[__] ~~ "]*(1)" :> x];
   Clear[CO]; ToExpression[StringReplace[Import[odir <> "kf/" <> fam <> "X/K_dot_sl.txt", "Text"], "d" -> "dKira"]];
   dv = Cases[DownValues[CO], HoldPattern[Verbatim[HoldPattern][CO[DOT[0, 0, i_Integer], mm_]] :> v_] :> {i, mm, v}];
   kms = Get[odir <> "Kfam/" <> fam <> "_sl.m"]["Masters"];
   ext = Complement[Union[dv[[All, 2]]], kms];
   If[ext =!= {}, Print["x138: dotted integrals not reduced to the masters (seeds too small): ", InputForm[Take[ext, UpTo[5]]]],
    Do[Module[{X = xs[[i]], sps, gam},
       whyNone = {};
       sps = Select[Quiet[regionSpecs[fl, X]], (Switch[#["cls"], "-1", -1, "-3", -3, "-4", -4, _, -2] == -2 && Round[(#["aexp"] + 2 eps) /. eps -> 0] == -2) &];
       gam = Table[Together[Total[Select[dv, #[[1]] == i && #[[2]] === msOld[[S]][[a]] &][[All, 3]]] /. {dKira -> 4 - 2 eps, s23 -> y}], {a, n}];
       If[nbq, gam = Together[gam . AinvY]];
       AppendTo[dotAll, <|"X" -> X, "gam" -> gam|>]; dotNeed = Max[dotNeed, 1 - Min[Append[val /@ DeleteCases[gam, 0], 0]]];   (* x144: every dotted integral is diagnosed *)
       If[Length[sps] != 1, Print["x138: X = ", X, ": ", Length[sps], " specs at (lam, k) = (-2, -2); why ", InputForm[Union[whyNone]]],
        AppendTo[dotD, <|"X" -> X, "sp" -> Join[sps[[1]], <|"lam" -> -2, "k" -> -2, "m" -> 0|>], "gam" -> gam|>];
        dotNeed = Max[dotNeed, 1 - Min[Append[val /@ DeleteCases[gam, 0], 0]]];   (* x143: k up to 1 for the diagnosis *)
        stamp["x138: X = ", X, ": spec ", sps[[1]]["cls"], ", ", Count[gam, x_ /; x =!= 0], " disc masters, lowest power of y ", Min[Append[val /@ DeleteCases[gam, 0], 0]],
         "; masters outside the disc subsystem ", Length[Complement[Union[Select[dv, #[[1]] == i &][[All, 2]]], ms]]]]], {i, Length[xs]}]]]];
(* x370 block A (2026-12-18, notes item 244(aj)): Laurent order at s23 = 0 of the amplitude coefficients w = K (. Ainv); the threshold
   coefficients at s23^-1 need the Frobenius rows up to k = zPK - 1 *)
If[! (gen && radq === {} && ybr === 0), Print["X370: needs the general frame with y_b = 0"]; Exit[7]];
zkfa = If[Environment["X370_KFILE"] === $Failed, Get[odir <> "Kfam/" <> fam <> "_sl.m"], Get[odir <> Environment["X370_KFILE"]]];
xodir = If[Environment["X370_ODIR"] === $Failed, "logs_x01/x370c", Environment["X370_ODIR"]]; zidx = dsc["Idx"][[S]];
If[msOld[[S]] =!= zkfa["Masters"][[zidx]], Print["X370: master lists of the subsystem and of the amplitude file differ"]; Exit[7]];
zkeys = Select[Keys[zkfa["K"]], ListQ[#] && #[[1]] =!= "qq_UU_v3" &];
zlaur[x_] := If[x === 0, {Infinity, 0}, With[{tt = Together[x]}, {Exponent[Numerator[tt], y, Min] - Exponent[Denominator[tt], y, Min], tt}]];
zw = Association[Table[key -> Map[zlaur, If[nbq, Map[Together, (zkfa["K"][key][[zidx]] /. s23 -> y) . AinvY], zkfa["K"][key][[zidx]] /. s23 -> y]], {key, zkeys}]];
zPK = Max[0, -Min[Append[Select[Flatten[Table[zw[key][[All, 1]], {key, zkeys}]], IntegerQ], 0]]];
stamp["X370: ", Length[zkeys], " keys; pole order of the amplitude coefficients at s23 = 0: ", zPK];
ztop = 1;   (* x370b: threshold coefficients through s23^1 *)
kc = Max[2, Max[Append[#["k"] & /@ specL, 0]], dotNeed];
kc = Max[kc, zPK + ztop];   (* x370b *)
If[ser, With[{sb = Length[bstep]},
   p = Max[0, -SelectFirst[Range[-p0 - sb, 0], AnyTrue[Flatten[tS[sb, #]], Function[x, x =!= 0]] &, 0]]; jmax = p + kc;
   Ti = Association[Table[i -> tS[sb, i], {i, -p, kc}]]; Ai = Table[aS[sb, i], {i, 0, jmax}]],
 p = Max[0, -Min[Map[val, Ty, {2}]]]; jmax = p + kc;
 Ti = Association[Table[i -> Map[back[red[Together[sco[#, kc, i]]]] &, Ty, {2}], {i, -p, kc}]];
 Areg = Together[A - Rb/(y - ybr)];
 Ai = Table[Map[back[red[Together[sco[#, jmax, i]]]] &, Areg, {2}], {i, 0, jmax}]];
Ci = Table[DiagonalMatrix[Map[If[# === 0, 0, back[red[Together[sco[#, jmax, i]]]]] &, Cy]], {i, 0, jmax}];   (* x110zf: twist, regular at y_b *)
Spl = With[{q = Select[args, StringStartsQ[#, "spl="] &]}, If[q === {}, 3, ToExpression[StringDrop[q[[1]], 4]]]]; Ke = K + 12 + Max[0, Spl - 3]; KP = K + 2;   (* x142: spl=N elimination steps *)   (* pinch rows exact to eps^KP *)
cutP[ex_] := If[ex === 0, 0, Total[Table[eps^j Coefficient[ex, eps, j], {j, Exponent[ex, eps, Min], KP}]]];
ordE[x_] := If[x === 0, Infinity, With[{t = Together[x]}, Exponent[Numerator[t], eps, Min] - Exponent[Denominator[t], eps, Min]]];
qT = Max[0, -Min[Append[Flatten[Table[Map[ordE, Ti[i], {2}], {i, -p, kc}]], 0]]];
(* x166q (notes item 230): Areg_i has eps poles (order q_i); they were dropped by epsC.  With qA = Max Ceiling[q_i/(i + 1)] the scaled
   U~_j = eps^(j qA) U_j obeys the same recursion with A~_i = eps^((i + 1) qA) Areg_i, which has no eps pole; U_j = eps^(-j qA) U~_j. *)
qA = If[gen, Max[0, Max[Table[Ceiling[-Min[Append[Flatten[Map[ordE, Ai[[i + 1]], {2}]], 0]]/(i + 1)], {i, 0, jmax}]]], 0];
Ke = Ke + qA jmax;
Print["x166q: eps pole orders of Areg_i (i = 0..jmax): ", If[gen, Table[-Min[Append[Flatten[Map[ordE, Ai[[i + 1]], {2}]], 0]], {i, 0, jmax}], {}], "; qA = ", qA, "; Ke = ", Ke];
Kv = Ke - qT - qA jmax;   (* T_i (poles up to eps^-qT) truncated at Ke times U (exact to Ke): rows exact through eps^Kv; higher terms dropped *)
Useries = If[gen, Module[{epsC, Rp, R0, Ap, inv},
   epsC[x_, mx_] := If[x === 0, ConstantArray[0, mx + 1], With[{sr = Expand[Normal[Series[x, {eps, 0, mx}]]]}, Table[Coefficient[sr, eps, q], {q, 0, mx}]]];   (* Coefficient: an eps-free x is not a SeriesData *)
   Rp = Transpose[Map[epsC[#, Ke] &, Rb, {2}], {2, 3, 1}];   (* Rp[[p+1]] = eps^p coefficient of R *)
   (* x130: exact nilpotency (machine Eigenvalues of a nilpotent Jordan block are O(1e-16)^(1/size), not < 1e-12) *)
   R0 = Rp[[1]]; If[Min[Map[ordE, Rb, {2}]] < 0, Print["residue has eps poles"]; Exit[2]];
   If[Max[Abs[N[MatrixPower[R0, n], 30]]] > 10^-20, Print["R0 not nilpotent"]; Exit[2]];
   Ap = Table[Transpose[Map[epsC[eps^((i + 1) qA) #, Ke] &, Ai[[i + 1]], {2}], {2, 3, 1}], {i, 0, jmax}];   (* Ap[[i+1, p+1]] *)
   inv = Table[Inverse[j IdentityMatrix[n] - R0], {j, 1, jmax}];
   Association[Table[l -> Module[{U = Table[Table[0 Bl[l], {m, 0, Ke}], {j, 0, jmax}], blm = Map[epsC[#, Ke] &, Bl[l], {2}],
       Nlp = Transpose[Map[epsC[#, Ke] &, NlE[l], {2}], {2, 3, 1}], nl0},
      nl0 = AnyTrue[Flatten[Nlp[[1]]], # =!= 0 &];
      Do[U[[1, m + 1]] = blm[[All, All, m + 1]], {m, 0, Ke}];
      Do[Do[With[{Q = Sum[Ap[[i + 1, p + 1]] . U[[j - i, m - p + 1]], {i, 0, j - 1}, {p, 0, m}] +
            Sum[Rp[[p + 1]] . U[[j + 1, m - p + 1]], {p, 1, m}] - If[m >= 1, l U[[j + 1, m]], 0] - Sum[U[[j + 1, m - p + 1]] . Nlp[[p + 1]], {p, 1, m}]},
          U[[j + 1, m + 1]] = Expand[inv[[j]] . Q];
          If[nl0, Do[U[[j + 1, m + 1]] = Expand[inv[[j]] . (Q - U[[j + 1, m + 1]] . Nlp[[1]])], {Length[Nlp[[1]]]}]]], {m, 0, Ke}], {j, 1, jmax}];   (* x131: Sylvester by nilpotent iteration *)
      Table[Expand[eps^(-j qA) Sum[eps^m U[[j + 1, m + 1]], {m, 0, Ke}]], {j, 0, jmax}]], {l, lams}]]],
 Association[Table[l -> Module[{U = Table[Table[If[j == 0 && m == 0, Bl[l], 0 Bl[l]], {m, 0, Ke}], {j, 0, jmax}]},
      Do[Do[U[[j + 1, m + 1]] = (If[m >= 1, Rb . U[[j + 1, m]] - U[[j + 1, m]] . Jl[l] + Sum[Ai[[i + 1]] . U[[j - i, m]], {i, 0, j - 1}], 0 Bl[l]] -
           Sum[Ci[[i + 1]] . U[[j - i, m + 1]], {i, 0, j - 1}])/j, {m, 0, Ke}], {j, 1, jmax}];
      Table[Sum[eps^m U[[j + 1, m + 1]], {m, 0, Ke}], {j, 0, jmax}]], {l, lams}]]];
(* eps-Laurent polynomials (truncated at Ke) instead of rational functions of eps: Laurent coefficients of the rows of T_i, memoized *)
trS[ex_] := Expand[Normal[Series[ex, {eps, 0, Ke}]]];
TiRow[i_, m_] := TiRow[i, m] = Map[If[# === 0, 0, trS[#]] &, Ti[i][[m]]];
rowOf[m_, l_, k_] := Module[{rv = ConstantArray[0, d]},
   rv[[off[l] + Range[Length[Jl[l]]]]] = Map[cutE, Expand[Sum[If[k - i >= 0 && k - i <= jmax, TiRow[i, m] . Useries[l][[k - i + 1]], 0], {i, -p, k}]]]; rv];
cutE[ex_] := If[ex === 0, 0, Total[Table[eps^j Coefficient[ex, eps, j], {j, Exponent[ex, eps, Min], Kv}]]];
jordan[rv_, l_] := Rest[NestList[Expand[# . SparseArray[Band[{1, 1}] -> Table[Jl[q] - If[q === l, l, 0] IdentityMatrix[Length[Jl[q]]], {q, lams}]]] &, rv,
     Length[Jl[l]] - 1]];   (* log partners: rv . (J - lam)^j, j >= 1 *)
If[gen && jordG, jordan[rv_, l_] := Module[{ix = off[l] + Range[Length[Jl[l]]], w, out = {}}, w = rv[[ix]];
    Do[w = Map[If[# === 0, 0, cutE[trS[#]]] &, Expand[w . NlE[l]]]; If[AnyTrue[w, # =!= 0 &], AppendTo[out, ReplacePart[ConstantArray[0, d], Thread[ix -> w]]]],
     {Length[Jl[l]] - 1}]; out]];   (* x131 *)
stamp["Laurent order of T at y_b ", p, "; Frobenius to j = ", jmax, "; eps poles of T ", qT, ", rows exact to eps^", Kv];
(* rows: {label, row vector (eps-series), rhs spec or 0} *)
allRows = {};
Do[Module[{rv = rowOf[sp["m"], sp["lam"], sp["k"]]}, AppendTo[allRows, {{"region", sp["m"], sp["cls"], sp["k"]}, rv, sp}];
   Do[AppendTo[allRows, {{"region-log", sp["m"], sp["k"]}, q, 0}], {q, jordan[rv, sp["lam"]]}]], {sp, specL}];
qg0[dd_] := qg0[dd] = Max[Append[Flatten[Table[If[dd["gam"][[a]] === 0, {}, Table[-Min[0, ordE[sco[dd["gam"][[a]], 2 + p, j]]], {j, val[dd["gam"][[a]]], 2 + p}]], {a, n}]], 0]];   (* x145 *)
dotRow[dd_, k_] := Module[{gam = dd["gam"], rv = ConstantArray[0, d]},
   Do[If[gam[[a]] =!= 0, Do[With[{gj = trS[back[red[Together[sco[gam[[a]], k + p, j]]]]]}, If[gj =!= 0, rv = rv + Expand[gj rowOf[a, -2, k - j]]]],
      {j, val[gam[[a]]], k + p}]], {a, n}]; rv];   (* x143 *)
Do[Module[{gam = dd["gam"], k = -2, rv, qg},
   qg = Max[Append[Flatten[Table[If[gam[[a]] === 0, {}, Table[-Min[0, ordE[sco[gam[[a]], k + p, j]]], {j, val[gam[[a]]], k + p}]], {a, n}]], 0]];
   rv = dotRow[dd, k];
   rv = Map[If[# === 0, 0, Total[Table[eps^jj Coefficient[#, eps, jj], {jj, Exponent[#, eps, Min], Kv - qg}]]] &, Expand[rv]];
   AppendTo[allRows, {{"dot", dd["X"], qg}, rv, Append[dd["sp"], "qg" -> qg]}];
   Do[AppendTo[allRows, {{"dot-log", dd["X"], qg}, q, 0}], {q, jordan[rv, -2]}];
   stamp["x138: dotted row X = ", dd["X"], ", eps poles of the IBP coefficients ", qg]], {dd, dotD}];   (* x138 *)
(* x145 (notes item 191(e)): soft-collinear ratio rows.  Lines 1-4 form a soft loop (l = momentum of the soft cut line, ~ y), lines 5-8 a hard
   one-loop box at k2 -> -P (light-like at y = 0).  The factorized region's leading power is H(eps) x S(a1..a4) with the soft integral
   S = Int d^dl/(-l^2)^a2 (-2 l.v1)^a1 (-2 l.v3)^a3 (M - 2 l.v4)^a4 = G(2a2+c-d) G(e-a1) G(e-a3) G(a1+a3-e)/(G(a1) G(a2) G(a3) G(a4)) A^(e-a1-a3) B^(a3-e) C^(a1-e) M^(d-2a2-c),
   A = 2 v1.v3, B = 2 v1.v4, C = 2 v3.v4, e = d/2 - a2, c = a1 + a3 + a4, M = -kap y.  An integral W with dots on lines 1-4 only has the same H:
   row_W(k_W) - (-1)^(da2) (S_W/S_ref) row_ref(-1) = 0 (no H needed), when the factorized region is alone at that power for W and the reference. *)
If[gen && MemberQ[args, "softr"], Module[{gr, sc, lines4, cand, i0, sig, wv, w2, typ, ok4},
   gr = {{0, (1 + 3)/2, (1 + 3 - s23 + (-1/2))/2}, {(1 + 3)/2, -1, -(1 + (-1/2))/2}, {(1 + 3 - s23 + (-1/2))/2, -(1 + (-1/2))/2, 0}};
   sc[u_, v_] := u . gr . v;
   lines4 = fl[[1 ;; 4]];
   ok4 = AllTrue[lines4, #[[1, 1]] == 0 && Abs[#[[1, 2]]] == 1 &];
   cand = If[! ok4, None, SelectFirst[Range[4], Function[i, AllTrue[DeleteCases[Range[4], i], Function[j,
         With[{w = lines4[[j, 1, 2]] lines4[[i, 1, 2]] lines4[[i, 2]] - lines4[[j, 2]]}, Together[sc[w, w] /. s23 -> 0] === 0 && w =!= {0, 0, 0}]]]], None]];
   If[cand === None, Print["x145: lines 1-4 are not a soft loop"], Module[{ii = cand, ws, vs, kl, ek, A, B, C, kap, Sf, sdat},
     ws = Table[lines4[[j, 1, 2]] lines4[[ii, 1, 2]] lines4[[ii, 2]] - lines4[[j, 2]], {j, 4}];   (* line j momentum = sig_j l + w_j . e *)
     vs = Table[lines4[[j, 1, 2]] lines4[[ii, 1, 2]] ws[[j]], {j, 4}];   (* -D_j = -w_j^2 - 2 l . (sig_j w_j) *)
     kl = Select[DeleteCases[Range[4], ii], Together[sc[ws[[#]], ws[[#]]]] =!= 0 &];
     ek = Select[DeleteCases[Range[4], ii], Together[sc[ws[[#]], ws[[#]]]] === 0 &];
     If[Length[kl] != 1 || Length[ek] != 2, Print["x145: soft loop not (cut, 2 eikonal, 1 linear): ", {kl, ek}], 
      kap = Together[sc[ws[[kl[[1]]]], ws[[kl[[1]]]]]/s23];
      If[! NumericQ[kap], Print["x145: linear line not proportional to s23"], 
       A = 2 sc[vs[[ek[[1]]]], vs[[ek[[2]]]]] /. s23 -> 0; B = 2 sc[vs[[ek[[1]]]], vs[[kl[[1]]]]] /. s23 -> 0; C = 2 sc[vs[[ek[[2]]]], vs[[kl[[1]]]]] /. s23 -> 0;
       Sf[ix_] := With[{a1 = ix[[ek[[1]]]], a2 = ix[[ii]], a3 = ix[[ek[[2]]]], a4 = ix[[kl[[1]]]]}, With[{e = 2 - eps - a2, c = a1 + a3 + a4},
          Gamma[2 a2 + c - 4 + 2 eps] Gamma[e - a1] Gamma[e - a3] Gamma[a1 + a3 - e]/(Gamma[a1] Gamma[a2] Gamma[a3] Gamma[a4]) A^(e - a1 - a3) B^(a3 - e) C^(a1 - e) kap^(4 - 2 eps - 2 a2 - c)]];
       stamp["x145: soft loop: cut line ", ii, ", eikonal ", ek, ", linear ", kl, " (kap ", kap, "); A, B, C = ", {A, B, C}];
       Do[Module[{X = dd["X"], ref, mref, da, kW, rho, rvW, rvR, rv, qr},
          ref = ReplacePart[X, Thread[Range[4] -> 1]]; mref = FirstPosition[List @@@ ms, ref, {0}, {1}][[1]];
          If[mref > 0 && X =!= ref && Take[X, {5, 9}] === Take[ref, {5, 9}] && AllTrue[Take[X, 4], # >= 1 &],
           da = Take[X, 4] - 1; kW = -1 - (2 da[[ii]] + Total[da] - da[[ii]]);
           rho = FullSimplify[FunctionExpand[(-1)^da[[ii]] Sf[X]/Sf[ref]]];
           qr = Max[0, -Exponent[Expand[Normal[Series[rho, {eps, 0, 2}]]], eps, Min]];
           rvW = dotRow[dd, kW]; rvR = rowOf[mref, -2, -1];
           rv = Map[If[# === 0, 0, Total[Table[eps^jj Coefficient[#, eps, jj], {jj, Exponent[#, eps, Min], Kv - qg0[dd] - qr}]]] &, Expand[rvW - trS[rho] rvR]];
           AppendTo[allRows, {{"softr", X, qg0[dd] + qr}, rv, 0}];
           stamp["x145: soft ratio row W = ", X, " (k = ", kW, ") vs master ", mref, " (k = -1): rho = ", InputForm[rho]]]], {dd, dotAll}]]]]]]];
(* x146 (notes item 192): option sh: soft x hard region rows.  Lines 1-4 (k2 only) = soft loop (cut line ii with l = its momentum ~ y,
   eikonal e1, e2, linear line kl with M = -kap y); the k1 lines = hard two-mass-hard box at k2 -> K (l = 0), unit indices.  At (lam, k) = (-2, 4 - 2 a_ii - c):
   K_m = (-1)^Sum[a] S_E H_E kap^aexp,  S_E = G(2a2+c-d) G(e-a1) G(e-a3) G(a1+a3-e)/(G(a1) G(a2) G(a3) G(a4)) (-1)^a1 |A|^(e-a1-a3) |B|^(a3-e) C^(a1-e)
   (A = 2 v1.v3 < 0, B = 2 v1.v4 < 0, C = 2 v3.v4 > 0: the -i0 continuation of the Feynman-parameter result), H_E = x146_hbox (Euclidean box).
   Added only where the census minimum at lam = -2 is that k and that facet is the only one at that k. *)
If[gen && MemberQ[args, "sh"], Module[{gr, sc, l4, ok4, ii, ws, vs, kl, ek, A, B, C, kap, hl, done = {}},
   gr = {{0, (1 + 3)/2, (1 + 3 - s23 + (-1/2))/2}, {(1 + 3)/2, -1, -(1 + (-1/2))/2}, {(1 + 3 - s23 + (-1/2))/2, -(1 + (-1/2))/2, 0}};
   sc[u_, v_] := u . gr . v;
   l4 = Select[Range[Length[fl]], fl[[#, 1, 1]] == 0 &]; hl = Select[Range[Length[fl]], fl[[#, 1, 1]] != 0 &];
   ok4 = l4 === {1, 2, 3, 4} && AllTrue[fl[[l4]], Abs[#[[1, 2]]] == 1 &];
   ii = If[! ok4, None, SelectFirst[l4, Function[i, AllTrue[DeleteCases[l4, i], Function[j,
         With[{w = fl[[j, 1, 2]] fl[[i, 1, 2]] fl[[i, 2]] - fl[[j, 2]]}, Together[sc[w, w] /. s23 -> 0] === 0 && w =!= {0, 0, 0}]]]], None]];
   If[ii === None, Print["x146 sh: lines 1-4 are not a soft loop"], 
    ws = Table[fl[[j, 1, 2]] fl[[ii, 1, 2]] fl[[ii, 2]] - fl[[j, 2]], {j, 4}]; vs = Table[fl[[j, 1, 2]] fl[[ii, 1, 2]] ws[[j]], {j, 4}];
    kl = Select[DeleteCases[l4, ii], Together[sc[ws[[#]], ws[[#]]]] =!= 0 &]; ek = Select[DeleteCases[l4, ii], Together[sc[ws[[#]], ws[[#]]]] === 0 &];
    If[Length[kl] != 1 || Length[ek] != 2, Print["x146 sh: soft loop not (cut, 2 eikonal, 1 linear)"], 
     kap = Together[sc[ws[[kl[[1]]]], ws[[kl[[1]]]]]/s23];
     A = 2 sc[vs[[ek[[1]]]], vs[[ek[[2]]]]] /. s23 -> 0; B = 2 sc[vs[[ek[[1]]]], vs[[kl[[1]]]]] /. s23 -> 0; C = 2 sc[vs[[ek[[2]]]], vs[[kl[[1]]]]] /. s23 -> 0;
     If[! (B < 0 && C > 0), {B, C} = {C, B}; ek = Reverse[ek]];   (* e1 = the eikonal line with B = 2 v1.v4 < 0 *)
     If[! (NumericQ[kap] && kap > 0 && A < 0 && B < 0 && C > 0), Print["x146 sh: sign pattern not implemented: kap A B C = ", {kap, A, B, C}],
      Do[Module[{ix = List @@ ms[[m]], hard, Q, E4, zp, lab, pT, a1, a2, a3, a4, c, e, am, kk, Sf, H, Km, rhs, cmin},
         a1 = ix[[ek[[1]]]]; a2 = ix[[ii]]; a3 = ix[[ek[[2]]]]; a4 = ix[[kl[[1]]]];
         If[Min[a1, a2, a3, a4] < 1 || ! KeyExistsQ[regS, m] || ! KeyExistsQ[regS[m][[1]], -2], Continue[]];
         c = a1 + a3 + a4; kk = 4 - 2 a2 - c;
         If[regS[m][[1]][-2] =!= kk || ! KeyExistsQ[regC, m] || Count[regC[m][-2], kk] != 1, Continue[]];
         If[AnyTrue[ix[[hl]], # < 0 &], AppendTo[done, {m, "numerator on a hard line"}]; Continue[]];
         hard = Select[hl, ix[[#]] > 0 &];
         If[Length[hard] != 4 || ! AllTrue[ix[[hard]], # == 1 &], AppendTo[done, {m, "hard part not a unit box"}]; Continue[]];
         Q = Table[fl[[j, 1, 1]] (fl[[j, 1, 2]] fl[[ii, 1, 2]] fl[[ii, 2]] - fl[[j, 2]]), {j, hard}];
         E4 = Table[-sc[Q[[i]] - Q[[j]], Q[[i]] - Q[[j]]] /. s23 -> 0, {i, 4}, {j, 4}];   (* Euclidean E = -(Q_i - Q_j)^2 *)
         zp = Select[Subsets[Range[4], {2}], E4[[#[[1]], #[[2]]]] == 0 &];
         Which[
          (* x147: three light-like legs = one-mass box (K^2 = y -> 0); the zero pairs form the path l1-l2-l3-l4 *)
          Length[zp] == 3 && Sort[Table[Count[Flatten[zp], v], {v, 4}]] === {1, 1, 2, 2},
          lab = Module[{pth = {First[Select[Range[4], Count[Flatten[zp], #] == 1 &]]}},
             Do[AppendTo[pth, First[Complement[Flatten[Select[zp, MemberQ[#, Last[pth]] &]], pth]]], {3}]; pth];
          pT = {E4[[lab[[1]], lab[[3]]]], E4[[lab[[2]], lab[[4]]]], E4[[lab[[1]], lab[[4]]]]};   (* s, t, M *)
          If[MemberQ[pT, 0], AppendTo[done, {m, "vanishing one-mass box invariant " <> ToString[pT]}]; Continue[]];
          H = obSeries1[pT, 11],   (* Box_E to eps^9: rhs exact to eps^8 *)
          Length[zp] == 2 && Length[Intersection @@ zp] == 1,
          lab = With[{l2 = First[Intersection @@ zp]}, With[{l1 = First[DeleteCases[zp[[1]], l2]], l3 = First[DeleteCases[zp[[2]], l2]]},
             {l1, l2, l3, First[Complement[Range[4], {l1, l2, l3}]]}]];
          pT = {E4[[lab[[1]], lab[[3]]]], E4[[lab[[2]], lab[[4]]]], E4[[lab[[3]], lab[[4]]]], E4[[lab[[1]], lab[[4]]]]};   (* s, tau, M3, M4 *)
          If[MemberQ[pT, 0], AppendTo[done, {m, "vanishing box invariant " <> ToString[pT]}]; Continue[]];
          H = hbSeries[pT, 11],
          True, AppendTo[done, {m, "hard box type not implemented: zero pairs " <> ToString[zp]}]; Continue[]];
         If[H === $Failed, AppendTo[done, {m, "hard box failed " <> ToString[pT]}]; Continue[]];
         e = 2 - eps - a2; am = 4 - 2 eps - 2 a2 - c;
         Sf = Gamma[2 a2 + c - 4 + 2 eps] Gamma[e - a1] Gamma[e - a3] Gamma[a1 + a3 - e]/(Gamma[a1] Gamma[a2] Gamma[a3] Gamma[a4]) (-1)^a1 (-A)^(e - a1 - a3) (-B)^(a3 - e) C^(a1 - e);
         Km = (-1)^Total[ix] Sf kap^am H;
         rhs = Expand[Normal[Series[Sin[Pi am]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(-2 eps) spv^kk Km, {eps, 0, 8}]]];
         AppendTo[allRows, {{"twin", m, "sh", kk}, rowOf[m, -2, kk], <|"twinRhs" -> rhs, "lam" -> -2, "k" -> kk, "exact" -> 8|>}];   (* label twin: exactness from "exact" *)
         AppendTo[done, {m, "row at k = " <> ToString[kk]}];
         stamp["x146 sh: master ", m, " ", ms[[m]], ": hard box (s, tau, M3, M4)_E = ", pT, ", soft A B C = ", {A, B, C}, ", rhs lowest ", N[Take[Select[Table[{o, Coefficient[rhs, eps, o]}, {o, -6, 0}], #[[2]] =!= 0 &], UpTo[2]], 12]]],
       {m, n}]]]];
   stamp["x146 sh: ", InputForm[done]]]];
nReg = Length[allRows];
Do[If[ListQ[Em[[m]]] && (! MemberQ[Em[[m]], l] || KeyExistsQ[nMin[[m]], l]),
   Do[Module[{rv = rowOf[m, l, k]}, Do[AppendTo[allRows, {{"zero", m, l, k}, q, 0}], {q, Prepend[jordan[rv, l], rv]}]],
    {k, -p, If[MemberQ[Em[[m]], l], Min[kc, nMin[[m]][l] - 1], kc]}]], {m, n}, {l, lams}];
iwvB = <||>;
With[{tw = Select[args, StringStartsQ[#, "twin="] &]}, If[tw =!= {}, Do[Module[{pp = StringSplit[q, ":"], mA, famB, mB, cfB, lamT, eB, b0B, SB, TyB, cf,
     csB, offB, blB, T0B, rowB, spvB, ser, ex},
    {mA, famB, mB, cfB, lamT} = {ToExpression[pp[[1]]], pp[[2]], ToExpression[pp[[3]]], pp[[4]], ToExpression[pp[[5]]]};
    eB = Get[odir <> "Kfam/" <> famB <> "_sl_eformv.m"]; b0B = Get[odir <> "Kfam/" <> famB <> "_sl_b0.m"]; SB = eB["S"];
    cf = Get[odir <> "Kfam/" <> cfB]; csB = cf["c"];
    TyB = Together[DiagonalMatrix[1/b0B["c"][[SB]]] . (eB["Tdiag"][[SB, SB]] /. s23 -> eB["sub"]) . eB["Tglob"]];
    If[AnyTrue[TyB[[mB]], With[{t = Together[# /. y -> cf["yb"] + z]}, t =!= 0 && Exponent[Denominator[t], z, Min] > Exponent[Numerator[t], z, Min]] &],
     Print["twin: T of ", famB, " m", mB, " singular at y_b"]; Exit[6]];
    If[! MemberQ[lams, lamT] || ! MemberQ[cf["lams"], lamT], Print["twin: lambda ", lamT, " not populated"]; Exit[6]];
    T0B = Together[TyB[[mB]] /. y -> cf["yb"]];
    offB = Total[Length[First[cf["Bl"][#]]] & /@ Select[cf["lams"], # < lamT &]]; blB = cf["Bl"][lamT];
    rowB = trS /@ (T0B . blB); spvB = D[eB["sub"], y] /. y -> cf["yb"];
    ex = cf["kmin"] + Length[csB] - 1 + Min[Exponent[#, eps, Min] & /@ DeleteCases[rowB, 0]];
    ser = Expand[Sum[eps^(cf["kmin"] + j - 1) rowB . csB[[j]][[offB + Range[Length[First[blB]]]]], {j, Length[csB]}] /. IW[w_] :> IWB[famB, w]];
    ser = Expand[Normal[Series[(Abs[spv]/Abs[spvB])^(lamT eps), {eps, 0, ex - Exponent[ser, eps, Min]}]] ser];
    ser = Total[Table[eps^o Coefficient[ser, eps, o], {o, Exponent[ser, eps, Min], ex}]];
    iwvB = Join[iwvB, KeyMap[IWB[famB, #[[1]]] &, cf["IW"]]];
    AppendTo[allRows, {{"twin", mA, famB, mB}, rowOf[mA, lamT, 0], <|"twinRhs" -> ser, "lam" -> lamT, "k" -> 0, "exact" -> ex|>}];
    stamp["twin row m = ", mA, " <- ", famB, " m", mB, " (lam ", lamT, "): rhs exact to eps^", ex, "; spv ", spv, " / ", spvB,
     "; b0c ratio ", InputForm[Together[b0["c"][[S]][[mA]]/b0B["c"][[SB]][[mB]]]]]], {q, StringSplit[StringDrop[tw[[1]], 5], ","]}]]];
allRows = Select[allRows, AnyTrue[#[[2]], Function[c, c =!= 0]] &];
(* x110q: excl=<m>:<cls>[:<m>:<cls>...] drops those region rows (leave-one-out diagnosis); nozero drops the census zero rows *)
With[{ex = Select[args, StringStartsQ[#, "excl="] &]}, If[ex =!= {}, With[{pr = Partition[StringSplit[StringDrop[ex[[1]], 5], ":"], 2]},
    allRows = Select[allRows, ! (#[[1, 1]] === "region" && MemberQ[pr, {ToString[#[[1, 2]]], #[[1, 3]]}]) &]]]];
If[MemberQ[args, "nozero"], allRows = Select[allRows, #[[1, 1]] =!= "zero" &]];
(* x166y15 (2026-12-15, notes item 244(t)): option kiteneg1 drops every class -1 row (region, region-log, census zero) of a kite master
   (KTREE or KJ line); in F42 these six rows are the only ones inconsistent with the other 47 (x292, cons). *)
If[MemberQ[args, "kiteneg1"], Module[{kq, drop},
   kq[m_] := KeyExistsQ[ktA, List @@ ms[[m]]] || KeyExistsQ[kjA, List @@ ms[[m]]];
   drop = Select[allRows, MemberQ[{"region", "region-log", "zero"}, #[[1, 1]]] && Length[#[[1]]] >= 3 && IntegerQ[#[[1, 2]]] && kq[#[[1, 2]]] && ToString[#[[1, 3]]] === "-1" &][[All, 1]];
   allRows = Select[allRows, ! MemberQ[drop, #[[1]]] &];
   stamp["kiteneg1: dropped ", Length[drop], " class -1 rows of kite masters: ", InputForm[Union[drop]]]]];
(* x166y18 (2026-12-15, notes item 244(t)): option kitezero1 drops only the census zero rows of class -1 of kite masters (k below the census minimum);
   test of the census minimum k = 0 for these masters against the ray rows (item 199). *)
If[MemberQ[args, "kitezero1"], Module[{kq, drop},
   kq[m_] := KeyExistsQ[ktA, List @@ ms[[m]]] || KeyExistsQ[kjA, List @@ ms[[m]]];
   drop = Select[allRows, #[[1, 1]] === "zero" && kq[#[[1, 2]]] && ToString[#[[1, 3]]] === "-1" &][[All, 1]];
   allRows = Select[allRows, ! MemberQ[drop, #[[1]]] &];
   stamp["kitezero1: dropped ", Length[drop], " class -1 zero rows of kite masters: ", InputForm[Union[drop]]]]];
stamp["x166y19: masters with ray specs (x165c, store bypassed): ", InputForm[rayMs]];
stamp["rows: region ", Count[allRows, {{"region", __}, __}], ", region-log ", Count[allRows, {{"region-log", __}, __}], ", zero (census) ", Count[allRows, {{"zero", __}, __}]];
(* pinch rows (x103 machinery), only where the pinch conditions are verified (option) *)
If[usePinch, Module[{forms, M0, odd, M, fb, fp, nf, Bc, Jc, step, Pw, evp, posEv, Wp, regL, NL, Ec},
   forms = Select[Union[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[A]]], ! FreeQ[#, y] &];
   forms = (Expand[#/Coefficient[#, y, Exponent[#, y]]] &) /@ forms; nf = Length[forms];
   resM[pp_] := Map[Function[a, Module[{na = Numerator[a], da = Denominator[a], kk, Q, g, inv, jk},
        kk = 0; While[PolynomialRemainder[da, pp^(kk + 1), y] === 0, kk++];
        Which[kk == 0, 0, kk > 1, $Failed, True, Q = PolynomialQuotient[da, pp, y]; {g, {inv, jk}} = PolynomialExtendedGCD[Q D[pp, y], pp, y];
         Together[PolynomialRemainder[Together[na inv/g], pp, y]]]]], Together[A], {2}];
   M0 = resM /@ forms; odd = Select[Range[nf], ! FreeQ[M0[[#]], y] &];
   {forms, M} = Transpose[Join[Table[{forms[[f]], M0[[f]]}, {f, Complement[Range[nf], odd]}],
       Flatten[Table[Function[r, {y - r, Map[Expand, M0[[f]] /. y -> r, {2}]}] /@ ToRadicals[y /. Solve[forms[[f]] == 0, y]], {f, odd}], 1]]];
   nf = Length[forms];
   fb = SelectFirst[Range[nf], (forms[[#]] /. y -> yb) == 0 &]; fp = SelectFirst[Range[nf], Simplify[(forms[[#]] /. y -> yp) == 0] &];
   Bc = Join @@ Table[Transpose[Bl[l]], {l, lams}] // Transpose; Jc = SparseArray[Band[{1, 1}] -> Table[Jl[l], {l, lams}]] // Normal;
   step[P_] := Merge[Join[Flatten[Table[KeyValueMap[Function[{w, m}, With[{mm = Expand[M[[f]] . m]}, If[AllTrue[Flatten[mm], # === 0 &], Nothing, Prepend[w, f] -> mm]]], P],
         {f, DeleteCases[Range[nf], fb]}]], KeyValueMap[Function[{w, m}, With[{mm = Rb . m - m . Jc}, If[AllTrue[Flatten[mm], # === 0 &], Nothing, Prepend[w, 0] -> mm]]], P]], Total];
   Pw = NestList[step, <|{} -> Bc|>, KP];
   evp = Round[Re[Eigenvalues[N[M[[fp]], 40]]]]; posEv = Select[Union[evp], # > 0 &];
   Wp = Flatten[Table[NullSpace[Transpose[Expand[MatrixPower[M[[fp]] - l IdentityMatrix[n], Count[evp, l]]]]], {l, posEv}], 1];
   regL[w_List] := regL[w] = Which[w === {}, <|{} -> 1|>, First[w] =!= fp, <|w -> 1|>, AllTrue[w, # === fp &], <||>,
      True, Module[{kk = LengthWhile[w, # === fp &], u}, u = Drop[w, kk];
       Merge[Table[(-1/kk) # & /@ regL[Join[ConstantArray[fp, kk - 1], Take[u, q], {fp}, Drop[u, q]]], {q, 1, Length[u]}], Total]]];
   NL = Table[Merge[Flatten[KeyValueMap[Function[{w, m}, With[{wm = Expand[Wp . m]}, KeyValueMap[#1 -> #2 wm &, regL[w]]]], Pw[[k + 1]]]], Total], {k, 0, KP}];
   Ec = Sum[(eps Log[Abs[yp - yb]])^j MatrixPower[Jc, j]/j!, {j, 0, KP}];   (* truncated: polynomial in eps *)
   With[{Nser = Sum[eps^k Total[KeyValueMap[If[#1 === {}, 1, IW[#1]] #2 &, NL[[k + 1]]]], {k, 0, KP}] . Ec},
    Do[If[! MemberQ[exclP, a0], AppendTo[allRows, {{"pinch", a0}, Map[cutP, Expand[Nser[[a0]]]], 0}]], {a0, Length[Wp]}]];
   pinchData = <|"forms" -> forms, "fb" -> fb, "fp" -> fp|>;
   stamp["pinch rows added: ", Length[Wp]]]];
(* normalization: every row starts at eps^0 *)
With[{z0 = Select[Range[Length[allRows]], AllTrue[allRows[[#, 2]], # === 0 &] &]},   (* x132: identically zero rows (frame decoupled at that order) *)
  If[z0 =!= {}, Print["x132: dropped ", Length[z0], " identically zero rows; region rows among them (spec must vanish): ",
     InputForm[Select[allRows[[z0, 1]], #[[1]] === "region" &]]]; allRows = Delete[allRows, List /@ z0]]];
If[allRows === {}, Print["no rows (census data missing?)"]; Exit[4]];
nr = Length[allRows];
(* x370 block B (2026-12-18, notes item 244(aj)): threshold expansion of every amplitude structure,
     omega_key(y) = Sum_lam y^(lam eps) Sum_k y^k Sum_pw Log[y]^pw Om[key, lam, k, pw],
     Om = (Sum_i w_i . Row[lam, k - i]) . N_lam^pw/pw! . c_lam,   w_i = Laurent coefficients of K (. Ainv) at y = 0,
   Row[lam, k] = the exact Frobenius rows of the masters (rowOf), c = the stored constants.  No right-hand side is computed.
   Check of the frame: the zero rows of this run applied to the stored c.  Output logs_x01/x370b/<fam><suf>.txt, then exit. *)
Module[{zf, zc, zkmin, zkmax, zcs, zcmax, zKe, zhi, zwc, zRow, zo, zfmt, zzero, zres, zblS, zlow, zeps, zdq, zrk, zvec, zom, zlo, zex, zn = 0, zNl, zsr, zkeyS},
  zf = Get[odir <> "Kfam/" <> fam <> suf <> "_c166q.m"]; zkmin = zf["kmin"];
  zc = Block[{$MaxExtraPrecision = 60}, zf["c"] /. Dispatch[Normal[zf["G1"]]] /. Dispatch[Normal[zf["IW"]]] /. Dispatch[Normal[zf["IWB"]]]];
  If[KeyExistsQ[zf, "kmaxc"], zc = Take[zc, zf["kmaxc"] - zkmin + 1]];
  zkmax = zkmin + Length[zc] - 1;
  If[! FreeQ[zc, G1 | IW | IWB], Print["X370: unresolved words in c"]; Exit[7]];
  If[Length[First[zc]] =!= d, Print["X370: length of c ", Length[First[zc]], " != d = ", d]; Exit[7]];
  zcs = Sum[eps^o zc[[o - zkmin + 1]], {o, zkmin, zkmax}]; zcmax = Max[Abs[N[Flatten[zc], 20]]];
  zblS = Quiet[Check[zf["lams"] === lams && AllTrue[lams, AllTrue[Flatten[Together[zf["Bl"][#] - Bl[#]]], Function[x, x === 0]] &], False]];
  zlow[ex_] := If[ex === 0, Infinity, Exponent[ex, eps, Min]];
  zzero = Select[Range[nr], allRows[[#, 1, 1]] === "zero" &];
  zres = Table[With[{rv = allRows[[i, 2]]}, With[{lo = Min[zlow /@ rv], ex = Expand[rv . zcs]},
      {Max[Append[Abs[N[Table[Coefficient[ex, eps, o], {o, lo + zkmin, Min[lo + zkmax, Kv + zkmin]}], 20]], 0]],
       zcmax Max[Append[Abs[N[Flatten[Table[Coefficient[rv, eps, o], {o, lo, lo + zkmax - zkmin}]], 20]], 0]]}]], {i, zzero}];
  Print["X370 fam ", fam, " suf ", suf, " d ", d, " n ", n, " kmin ", zkmin, " kmax ", zkmax, " p ", p, " kc ", kc, " zPK ", zPK, " BlSame ", zblS, " zero rows ", Length[zzero],
   " max residual ", If[zzero === {}, "none", ScientificForm[Max[zres[[All, 1]]], 3]], " max relative ", If[zzero === {}, "none", ScientificForm[Max[Map[If[#[[2]] == 0, 0, #[[1]]/#[[2]]] &, zres]], 3]]];
  zKe = 8 + qT; zhi = p + ztop;   (* x370b: powers up to s23^ztop *)
  zeps[ex_] := If[ex === 0, 0, Expand[Normal[Series[ex, {eps, 0, zKe}]]]];
  zwc = Association[Table[key -> Module[{sr = Map[If[#[[2]] === 0 || #[[1]] > zhi, 0, Series[#[[2]], {y, 0, zhi}]] &, zw[key]]},
       Table[Map[If[# === 0, 0, zeps[Together[If[Head[#] === SeriesData, SeriesCoefficient[#, i], SeriesCoefficient[#, {y, 0, i}]]]]] &, sr], {i, -zPK, zhi}]], {key, zkeys}]];
  stamp["X370: Laurent coefficients of the amplitude vectors, z^", -zPK, " .. z^", zhi];
  zRow[l_, k_] := zRow[l, k] = Table[rowOf[m, l, k][[off[l] + Range[Length[Jl[l]]]]], {m, n}];
  zfmt[x_] := If[x === 0, "0,0,999", ToString[CForm[N[Re[x], 25]]] <> "," <> ToString[CForm[N[Im[x], 25]]] <> "," <> ToString[Floor[Accuracy[x]]]];
  (* x370c (2026-12-18, item 244(ak)): anatomy per master.  For the odd q qbar keys (nf^0, no cm) and powers k = 0, 1:
       A|key|lam|k|m|master|series  = Sum_i w_i[m] (Row[lam, k - i][m] . c_lam)   (orders up to eps^-2),
       M|lam|kk|m|series            = Row[lam, kk][m] . c_lam, the threshold coefficient of master m (three lowest orders),
       W|key|i|m|order:value        = lowest order of the Laurent coefficient w_i[m]. *)
  If[! DirectoryQ[odir <> xodir], Quiet[CreateDirectory[odir <> xodir]]];
  zo = OpenWrite[odir <> xodir <> "/" <> fam <> suf <> ".txt.tmp"];
  WriteString[zo, "HEAD ", fam, " ", suf, " d ", d, " n ", n, " kmin ", zkmin, " kmax ", zkmax, " p ", p, " zPK ", zPK, " BlSame ", ToString[zblS], " lams ", StringReplace[ToString[lams, InputForm], " " -> ""], "\n"];
  Module[{zsel, zT, zmm = {}, zmk = {}, zterm, zcl, zser, zmlab},
   zsel = Select[zkeys, With[{fk = Flatten[{#}]}, StringQ[fk[[1]]] && StringStartsQ[fk[[1]], "qqbar_"] && EvenQ[fk[[3]]] && fk[[4 ;; 6]] === {0, 0, 0}] &];
   zmlab[m_] := StringReplace[ToString[msOld[[S]][[m]], InputForm], " " -> ""];
   zser[ex_, hi_] := With[{lo = zlow[ex]}, StringRiffle[Table[ToString[o] <> ":" <> zfmt[Coefficient[ex, eps, o]], {o, lo, hi}], " "]];
   zT[l_, kk_] := zT[l, kk] = Expand[zRow[l, kk] . zcs[[off[l] + Range[Length[Jl[l]]]]]];
   Do[zkeyS = StringReplace[ToString[Flatten[{key}], InputForm], {" " -> "", "\"" -> "", "{" -> "", "}" -> ""}];
    Do[Do[
      zterm = Expand[Sum[zwc[key][[i + zPK + 1]] zT[l, k - i], {i, Max[-zPK, k - kc], Min[zhi, k + p]}]];
      If[ListQ[zterm], Do[If[zterm[[m]] =!= 0 && zlow[zterm[[m]]] <= -3,
         WriteString[zo, "A|", zkeyS, "|", l, "|", k, "|", m, "|", zmlab[m], "|", zser[zterm[[m]], -2], "\n"]; zn++;
         Do[If[zwc[key][[i + zPK + 1]][[m]] =!= 0 && zT[l, k - i][[m]] =!= 0, AppendTo[zmm, {l, k - i, m}]; AppendTo[zmk, {key, zkeyS, i, m}]], {i, Max[-zPK, k - kc], Min[zhi, k + p]}]], {m, n}]],
      {k, 0, 1}], {l, lams}], {key, zsel}];
   Do[With[{ex = zT[zq[[1]], zq[[2]]][[zq[[3]]]]}, WriteString[zo, "M|", zq[[1]], "|", zq[[2]], "|", zq[[3]], "|", zser[ex, zlow[ex] + 2], "\n"]], {zq, Union[zmm]}];
   Do[With[{ex = zwc[zq[[1]]][[zq[[3]] + zPK + 1]][[zq[[4]]]]}, WriteString[zo, "W|", zq[[2]], "|", zq[[3]], "|", zq[[4]], "|", zser[ex, zlow[ex] + 1], "\n"]], {zq, Union[zmk]}]];
  Close[zo]; RenameFile[odir <> xodir <> "/" <> fam <> suf <> ".txt.tmp", odir <> xodir <> "/" <> fam <> suf <> ".txt", OverwriteTarget -> True];
  stamp["X370 done ", zn, " lines"]; Exit[0]];
ordList[ex_, kmin_, kmax_] := Table[Coefficient[ex, eps, j], {j, kmin, kmax}];   (* ex: expanded Laurent polynomial *)
lowOrd[ex_] := If[ex === 0, Infinity, Exponent[ex, eps, Min]];
rOrd = Table[Min[lowOrd /@ allRows[[i, 2]]], {i, nr}];
vN = Table[Which[allRows[[i, 1, 1]] === "pinch", KP - rOrd[[i]], allRows[[i, 1, 1]] === "twin",   (* x110x: kmin = -1 assumed *)
     Min[Kv - rOrd[[i]], allRows[[i, 3]]["exact"] - rOrd[[i]] + 1], MemberQ[{"dot", "dot-log", "softr"}, allRows[[i, 1, 1]]], Kv - allRows[[i, 1, 3]] - rOrd[[i]], True, Kv - rOrd[[i]]], {i, nr}];   (* normalized row i is exact through eps^vN[[i]] *)
rowsL = Table[Expand[allRows[[i, 2]] eps^-rOrd[[i]]], {i, nr}];
lead[v_] := Table[Coefficient[c, eps, 0], {c, v}];
(* perturbative elimination (item 167(h)): W = left null vectors of L0, row-reduced (distinct pivots); pivot rows -> (W . rows)/eps,
   an invertible transformation over Laurent series; repeated until rank L0 = d (at most Spl times); the rhs get the same operations *)
trans = {};
Do[With[{L0t = lead /@ rowsL}, If[MatrixRank[L0t] == d, Break[]];
   With[{W = RowReduce[NullSpace[Transpose[L0t]]]}, With[{piv = Table[First[FirstPosition[w, x_ /; x =!= 0, {0}, {1}, Heads -> False]], {w, W}]},
     With[{new = Table[Expand[(W[[q]] . rowsL)/eps], {q, Length[W]}], nv = Table[Min[vN[[Flatten[Position[W[[q]], x_ /; x =!= 0, {1}, Heads -> False]]]]] - 1, {q, Length[W]}]},
      Do[rowsL[[piv[[q]]]] = new[[q]]; vN[[piv[[q]]]] = nv[[q]], {q, Length[W]}]];
     AppendTo[trans, {piv, W}]]]], {it, Spl}];
L0 = lead /@ rowsL; rk0 = MatrixRank[L0];
stamp["rows ", nr, "; leading matrix rank ", rk0, " of d = ", d, " after ", Length[trans], " elimination steps; shifted rows ",
  InputForm[allRows[[Flatten[trans[[All, 1]]], 1]]]];
If[rk0 < d, Module[{nn = NullSpace[L0]},
   Print["rank deficient: ", Length[nn], " free directions remain"];
   Do[Print["   null direction ", InputForm[v], " (per lambda: ", Table[l -> AnyTrue[v[[off[l] + Range[Length[Jl[l]]]]], # =!= 0 &], {l, lams}], ")"];
    Print["      populates (m, master, lam, k, census, refused?): ", InputForm[Select[Flatten[Table[{m, ms[[m]], l, k, Lookup[regS, m, {None}][[1]],
          MemberQ[refused[[All, 1]], m]}, {m, n}, {l, lams}, {k, 0, 1}], 2], Together[rowOf[#[[1]], #[[3]], #[[4]]] . v] =!= 0 &]]];
    Do[Print["      x143 dotted X = ", dd["X"], ": y-valuation of gam at the populated masters ",
       InputForm[Table[{m, val[dd["gam"][[m]]]}, {m, Union[Select[Flatten[Table[{m, k}, {m, n}, {k, 0, 1}], 1], Together[rowOf[#[[1]], -2, #[[2]]] . v] =!= 0 &][[All, 1]]]}]],
       "; (dotted row at k) . v, lowest eps order: ", InputForm[Table[{k, With[{q = Expand[dotRow[dd, k] . v]}, If[q === 0, "zero", Exponent[q, eps, Min]]]}, {k, -4, 1}]]], {dd, dotAll}], {v, nn}];
   Exit[3]]];
sh = Length[trans];
(* x155 option lazy=<n> (2026-12-08): only d rows enter the solve; the others are checks.  Cheap rows (Gamma, Euler, mf, 2f terms) are all
   computed; of the expensive ones (box2mh, box2me, tri3 keys or any other term type: t3, nested, hard boxes) only those needed for full rank
   (greedy on the leading matrix, cheap rows first) plus n more as checks.  Rows not computed are left out of okR (no check on them). *)
lazyN = With[{o = Select[args, StringStartsQ[#, "lazy="] &]}, If[o === {}, None, ToExpression[StringDrop[o[[1]], 5]]]];   (* x166x: also sh > 0 *)
(* x166x: rows a row depends on through the elimination steps (itself if never shifted) *)
supC[i_] := supC[i] = Module[{s0 = {i}, chg = True}, While[chg, chg = False;
     Do[Do[If[MemberQ[s0, tr[[1, q]]], With[{sp = Flatten[Position[tr[[2, q]], x_ /; x =!= 0, {1}, Heads -> False]]},
         If[! SubsetQ[s0, sp], s0 = Union[s0, sp]; chg = True]]], {q, Length[tr[[1]]]}], {tr, trans}]]; s0];
(* x166h (2026-12-12, notes item 220) option storecost: a region row whose constant is in the store is cheap, one that is not is expensive,
   whatever its type; with lazy=0 only the missing constants that the rank needs are evaluated here. *)
(* x166y11 (2026-12-15, notes item 244(s)): option kitecheap - every kiteS row is cheap, so all kite rows are evaluated and checked;
   output Kfam/<fam><suf>_c166k.m (the production _c166q.m is not written). *)
(* x166y19 (2026-12-15, notes item 244(u)) = x166y18 with region_ray_lines_sign_fix.m (sign of the ray offsets fixed); class -1 specs of masters
   that use raySpec carry "ray" and no store tags, so they are evaluated afresh; output Kfam/<F>_sl_c166r.m.
   x166y18 = x166y17 + option kitezero1.  x166y17 = x166y16 + option raycheck.  x166y16 = x166y15 + option kiteall + exact cons.  x166y15 = x166y14 + option kiteneg1.  x166y14 = x166y13 with the class of force= kept as a string (region labels carry the class string, e.g. "-1").  x166y13 = x166y12 + residuals of the forced rows at their exact orders.  x166y12 (2026-12-15, notes item 244(s)): option force=m:lam:k[,m:lam:k...] - those region rows are cheap, so they are evaluated and checked;
   output Kfam/<fam><suf>_c166k.m as in x166y11. *)
forceL = With[{o = Select[args, StringStartsQ[#, "force="] &]}, If[o === {}, {}, Map[{ToExpression[#[[1]]], #[[2]], ToExpression[#[[3]]]} &, StringSplit[StringSplit[StringDrop[o[[1]], 6], ","], ":"]]]];
costOf[i_] /; forceL =!= {} && allRows[[i, 3]] =!= 0 && Length[allRows[[i, 1]]] == 4 && MemberQ[forceL, allRows[[i, 1, 2 ;; 4]]] := 1;
(* x166y16 (2026-12-15, notes item 244(t)): option kiteall - every region row of a kite master (KTREE or KJ line) is cheap, so all are
   evaluated; with cons=n the consistent-row search uses the exact row matrix at 600 digits (the 20-digit inverse fails for rows of size 1e285). *)
kiteQ[m_] := KeyExistsQ[ktA, List @@ ms[[m]]] || KeyExistsQ[kjA, List @@ ms[[m]]];
costOf[i_] /; MemberQ[args, "kiteall"] && allRows[[i, 3]] =!= 0 && allRows[[i, 1, 1]] === "region" && IntegerQ[allRows[[i, 1, 2]]] && kiteQ[allRows[[i, 1, 2]]] := 1;
costOf[i_] /; MemberQ[args, "kitecheap"] && allRows[[i, 3]] =!= 0 && KeyExistsQ[allRows[[i, 3]], "kiteS"] := 1;
costOf[i_] /; MemberQ[args, "storecost"] && allRows[[i, 3]] =!= 0 && KeyExistsQ[allRows[[i, 3]], "sj"] :=
  If[storeGet[KeyTake[allRows[[i, 3]], {"sj", "sidx", "cls", "aexp"}], K + Max[0, rOrd[[i]]] + sh] =!= None, 1, 2];
costOf[i_] := With[{sp = allRows[[i, 3]]}, Which[sp === 0, 0, AnyTrue[{"box2mh", "box2me", "tri3", "kiteS"}, KeyExistsQ[sp, #] &], 2,
    KeyExistsQ[sp, "kite"] || KeyExistsQ[sp, "twinRhs"], 1,
    AllTrue[sp["terms"], #[[2]] === None || (ListQ[#[[2]]] && (! StringQ[#[[2, 1]]] || MemberQ[{"mf", "2f"}, #[[2, 1]]])) &], 1, True, 2]];
If[lazyN === None, need = Range[nr], Module[{cst = Table[costOf[i], {i, nr}], L0l = lead /@ rowsL, s0 = {}, exp0, ec},
   ec = Table[Count[cst[[supC[i]]], 2], {i, nr}];   (* x166x: expensive rows in the closure *)
   Do[If[Length[s0] < d && MatrixRank[L0l[[Append[s0, i]]]] > Length[s0], AppendTo[s0, i]], {i, SortBy[Range[nr], {ec[[#]] &, cst[[#]] &, # &}]}];
   exp0 = Select[s0, ec[[#]] > 0 &];
   need = Union @@ (supC /@ Union[Select[Range[nr], ec[[#]] == 0 &], exp0, Take[Complement[Select[Range[nr], ec[[#]] > 0 &], exp0], UpTo[lazyN]]]);
   If[sh > 0, stamp["lazy with shifted rows: closure adds ", Length[Complement[need, Union[Select[Range[nr], ec[[#]] == 0 &], exp0]]], " rows"]];
   stamp["lazy: ", Count[cst, 2], " expensive rows, ", Length[exp0], " needed for the rank (", InputForm[allRows[[exp0, 1]]], "), ",
    Length[need] - Count[cst[[need]], 0 | 1] - Length[exp0], " extra; computing ", Count[cst[[need]], 1 | 2], " of ", Count[cst, 1 | 2], " non-zero rows"]]];
(* x166d: option dump - the specs of the needed expensive rows not yet in the deep store, to keyval/dump/<fam>.m, then stop *)
If[MemberQ[args, "dump"], Module[{ex = Select[need, costOf[#] == 2 && allRows[[#, 3]] =!= 0 &], todo},
   todo = Select[ex, Function[r, With[{sp = allRows[[r, 3]]}, ! (KeyExistsQ[sp, "sidx"] && KeyExistsQ[sp, "sj"] &&
         FileExistsQ[odir <> "keyval/vcd/" <> fam <> "_" <> StringRiffle[ToString /@ sp["sidx"], "."] <> "_" <> ToString[sp["sj"]] <> ".m"])]]];
   stamp["dump: ", Length[todo], " of ", Length[ex], " needed expensive rows not in the deep store"];
   Do[With[{sp = allRows[[r, 3]]}, Print["ROW ", InputForm[allRows[[r, 1]]], " keys ", Keys[sp], " K ", K + Max[0, rOrd[[r]]] + sh,
       " terms ", If[KeyExistsQ[sp, "terms"], InputForm[Tally[If[#[[2]] === None, "Gamma", If[ListQ[#[[2]]] && StringQ[#[[2, 1]]], #[[2, 1]], "euler"]] & /@ sp["terms"]]], "-"]]], {r, todo}];
   Quiet[CreateDirectory[odir <> "keyval/dump"]];
   Put[<|"fam" -> fam, "K" -> K, "sh" -> sh, "rows" -> Table[<|"row" -> allRows[[r, 1]], "Kr" -> K + Max[0, rOrd[[r]]] + sh, "spec" -> allRows[[r, 3]]|>, {r, todo}]|>,
    odir <> "keyval/dump/" <> fam <> ".m"];
   stamp["dump done"]; Exit[0]]];
t3SeriesP[a_Integer, al_, b_Integer, be_, rho_, facs_List, key_String, K_Integer] := Module[{na = Max[0, -a], nb = Max[0, -b], Kx = K + 2,
    pf, ser, js, pv, hz, h1, hA, hA1, hB, hB1, qv, n, M, rhs, pv2, Pt, Qt, bet, res, Lx, Ls, L1, Hs, Ps, Qs, Xh, Xp, remH, remP, pcs, ih},
   If[a < -2 || b < -2, Throw["t3Series: endpoint power below -2"]];
   If[(na > 0 && al === 0) || (nb > 0 && (be === 0 || be === 1)), Throw["t3Series: unregulated endpoint"]];
   ser[ex_] := Normal[Series[ex, {eps, 0, Kx}]];
   pf = rho Product[(1 - x/f[[1]])^(f[[2]] eps), {f, facs}];
   js[w_] := Sum[eps^k jet[key, w, k], {k, 0, K + 1}];
   pv[t0_, d_] := ser[D[pf, {x, d}] /. x -> t0];
   stamp["      P: start; na nb ", {na, nb}];
   hz = If[na > 0, ser[pv[0, 0] js["T0"]], 0]; h1 = If[na > 1, ser[pv[0, 1] js["T0"] + pv[0, 0] js["T1"]], 0];
   hA = If[nb > 0, ser[pv[1, 0] js["A0"]], 0]; hA1 = If[nb > 1, ser[pv[1, 1] js["A0"] + pv[1, 0] js["A1"]], 0];
   hB = If[nb > 0, ser[pv[1, 0] js["B0"]], 0]; hB1 = If[nb > 1, ser[pv[1, 1] js["B0"] + pv[1, 0] js["B1"]], 0];
   stamp["      P: endpoint jets done"];
   qv = Take[{hB, -hB1}, nb]; n = na + nb;
   Qt = Sum[qv[[j + 1]] (1 - x)^j, {j, 0, nb - 1}];
   If[n == 0, Pt = 0, Module[{pc = Array[pcf, n, 0], P0, cnd = {}},
      P0 = Sum[pc[[j + 1]] x^j, {j, 0, n - 1}];
      If[nb > 0, AppendTo[cnd, (P0 /. x -> 1) == hA]]; If[nb > 1, AppendTo[cnd, (D[P0, x] /. x -> 1) == hA1]];
      If[na > 0, AppendTo[cnd, (P0 /. x -> 0) + (Qt /. x -> 0) == hz]];
      If[na > 1, AppendTo[cnd, (D[P0, x] /. x -> 0) + eps (Qt /. x -> 0) + (D[Qt, x] /. x -> 0) == h1]];
      {M, rhs} = CoefficientArrays[cnd, pc]; pv2 = LinearSolve[Normal[rhs], -Normal[M]];
      Pt = Expand[ser[P0 /. Thread[pc -> pv2]]]]];
   bet = Expand[ser[Sum[Coefficient[Pt, x, j] Beta[a + 1 + j + al eps, b + 1 + be eps], {j, 0, Max[0, n - 1]}] +
       Sum[qv[[j + 1]] Beta[a + 1 + al eps, b + j + 1 + (be - 1) eps], {j, 0, nb - 1}]]];
   stamp["      P: Hermite + Beta done"];
   res = Table[<|{} -> Coefficient[bet, eps, k]|>, {k, -2, K}];
   Lx = Select[<|{0} -> al, {1} -> be|>, # =!= 0 &]; Ls = Merge[Table[{f[[1]]} -> f[[2]], {f, facs}], Total]; L1 = <|{1} -> -1|>;
   Hs = Table[t3Hw[key, k], {k, 0, K}];
   stamp["      P: words H done, sizes ", Length /@ Hs];
   Ps = Table[Expand[Coefficient[Pt, eps, k]], {k, 0, K}]; Qs = Table[Expand[Coefficient[ser[Qt], eps, k]], {k, 0, K}];
   Xh = Table[Merge[Join[{<||>}, Table[gmul[expLb[Ls, i], Hs[[j - i + 1]]], {i, 0, j}]], Total], {j, 0, K}];
   stamp["      P: Xh done, sizes ", Length /@ Xh];
   Xp = Table[Merge[Join[{<|{} -> -Ps[[j + 1]]|>}, Table[(-Qs[[j - i + 1]] #) & /@ expLb[L1, i], {i, 0, j}]], Total], {j, 0, K}];
   stamp["      P: Xp done"];
   pcs = DeleteCases[apartT[x^a (1 - x)^b rho], {"poly", 0, _}];
   stamp["      P: partial fractions ", Length[pcs], " pieces, poles ", InputForm[Union[Cases[pcs, {"pole", _, s_, _} :> s]]]];
   ih[w_, c_] := Merge[Join[{<||>}, (c #) & /@ (intT[#, w] & /@ pcs)], Total];
   Do[remH = gclean[Merge[Join[{<||>}, Table[gmul[expLb[Lx, i], Xh[[k - i + 1]]], {i, 0, k}]], Total]];
    remP = gclean[Merge[Join[{<||>}, Table[gmul[expLb[Lx, i], Xp[[k - i + 1]]], {i, 0, k}]], Total]];
    stamp["      P: order ", k, ": remH ", Length[remH], " words, remP ", Length[remP], " words; coefficient leaves ", LeafCount[Values[remH]]];
    With[{tH = AbsoluteTiming[Merge[Join[{<||>}, KeyValueMap[ih, remH]], Total]], tP = AbsoluteTiming[Merge[Join[{<||>}, KeyValueMap[Function[{w, c}, intW[x^a (1 - x)^b c, w]], remP]], Total]]},
     stamp["      P: order ", k, ": intT over remH ", Round[tH[[1]], 0.1], " s (", Length[tH[[2]]], " words out), intW over remP ", Round[tP[[1]], 0.1], " s"];
     res[[k + 3]] = Merge[{res[[k + 3]], tH[[2]], tP[[2]]}, Total]], {k, 0, K}];
   stamp["      P: integrations done"];
   Table[gclean[Merge[Join[{<||>}, KeyValueMap[<|t3can[#1] -> #2|> &, r]], Total]], {r, res}]];
(* x156 option prof=<m>: timing breakdown of the first expensive row of master m, then exit *)
With[{o = Select[args, StringStartsQ[#, "prof="] &]}, If[o =!= {}, Module[{m0 = ToExpression[StringDrop[o[[1]], 5]], i0, sp, Kr, tt},
    i0 = SelectFirst[Range[nr], allRows[[#, 1, 2]] === m0 && allRows[[#, 3]] =!= 0 && costOf[#] == 2 &, None];
    If[i0 === None, Print["prof: no expensive row of master ", m0]; Exit[0]];
    sp = allRows[[i0, 3]]; Kr = K + Max[0, rOrd[[i0]]] + sh;
    stamp["prof: row ", InputForm[allRows[[i0, 1]]], " keys ", Keys[sp], " K ", Kr, " terms ", Length[sp["terms"]], ": ",
     InputForm[Tally[If[#[[2]] === None, "Gamma", If[ListQ[#[[2]]] && StringQ[#[[2, 1]]], #[[2, 1]] <> If[#[[2, 1]] === "t3", ":" <> ToString[Last[#[[2]]]], ""], "euler"]] & /@ sp["terms"]]]];
    If[KeyExistsQ[sp, "box2mh"], With[{id = sp["box2mh"][[1]]}, Do[tt = First[AbsoluteTiming[b2W[id, "U", k]; b2W[id, "V", k]]];
        stamp["   box words order ", k, ": ", Round[tt, 0.1], " s; sizes U ", Length[b2W[id, "U", k]], " V ", Length[b2W[id, "V", k]],
         "; letters ", InputForm[Union[Flatten[Keys[b2W[id, "U", k]]]]]], {k, 0, Kr + 2}]]];
    If[MemberQ[args, "prof2"], With[{tm = sp["terms"][[1]]}, Module[{nrm = Sin[Pi sp["aexp"]]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])), kin, r},
        kin = Max[0, Kr - lowOrdS[nrm tm[[1]]]];
        stamp["   prof2: t3Series args a al b be ", InputForm[tm[[2, 2 ;; 5]]], " rho ", InputForm[tm[[2, 6]]], " facs ", InputForm[tm[[2, 7]]], " key ", tm[[2, 8]], " K ", kin];
        r = t3SeriesP[tm[[2, 2]], tm[[2, 3]], tm[[2, 4]], tm[[2, 5]], tm[[2, 6]], tm[[2, 7]], tm[[2, 8]], kin];
        stamp["   prof2: done; output words per order ", Length /@ r]]]; Exit[0]];
    Do[With[{tm = sp["terms"][[j]]}, tt = AbsoluteTiming[specRhs[Append[sp, "terms" -> {tm}], sp["lam"], sp["k"], spv, Kr]];
       stamp["   term ", j, " ", If[tm[[2]] === None, "Gamma", If[ListQ[tm[[2]]] && StringQ[tm[[2, 1]]], tm[[2, 1]] <> " " <> ToString[Last[tm[[2]]]], "euler"]],
        ": ", Round[tt[[1]], 0.1], " s, ", LeafCount[tt[[2]]], " leaves"];
       If[MemberQ[args, "profcmp"], With[{to = AbsoluteTiming[specRhsSlow[Append[sp, "terms" -> {tm}], sp["lam"], sp["k"], spv, Kr]]},
         stamp["   term ", j, " x110q assembly: ", Round[to[[1]], 0.1], " s; difference zero: ", Expand[tt[[2]] - to[[2]]] === 0]]]], {j, Length[sp["terms"]]}];
    Exit[0]]]];
(* x161: each right-hand side as a sparse vector over GPL words, <|n -> <|w -> coef|>|> (value Sum coef G1[w], G1[{}] = 1): the
   ~10^6-leaf word sums of class -1 triangle rows are never built as one expression (one global Expand of such a sum took > 15 min, F92).
   The solve is linear algebra on these vectors; checks use their numerical values; c is written as Sum coef G1[w] (not expanded). *)
assoc = ! MemberQ[args, "noassoc"] && FreeQ[rowsL, IW | G1] && ! MemberQ[args, "numsolve"];   (* x166x: shifted rows allowed; not with words in the rows *)
aAdd[l_List] := Select[Map[Expand, Merge[l, Total]], # =!= 0 &];
aScale[c_, a_Association] := If[c === 0, <||>, Map[c # &, a]];
exToA[ex_, Kx_] := With[{e = Expand[ex]}, If[e === 0, <||>, Select[Association[Table[n -> Select[<|{} -> Coefficient[e, eps, n]|>, # =!= 0 &],
       {n, Exponent[e, eps, Min], Kx}]], Length[#] > 0 &]]];
fastConvA[pre_, es_List, off_Integer, Kx_Integer, rp_] := Module[{jn, imin, lo, ps, out = <||>},
   If[pre === 0, Return[<||>, Module]];
   jn = Select[Range[Length[es]], Length[es[[#]]] > 0 &]; If[jn === {}, Return[<||>, Module]];
   imin = First[jn] + off; lo = lowOrdS[pre]; If[lo + imin > Kx, Return[<||>, Module]];
   ps = With[{sr = Series[pre, {eps, 0, Kx - imin}]}, Select[Table[{n, SeriesCoefficient[sr, n]}, {n, lo, Kx - imin}], #[[2]] =!= 0 &]];
   Do[With[{acc = aAdd[Join[{<||>}, Flatten[Table[With[{j = n - p[[1]] - off}, If[1 <= j <= Length[es] && Length[es[[j]]] > 0,
            {Map[(p[[2]] #) /. rp &, es[[j]]]}, {}]], {p, ps}], 1]]]}, If[Length[acc] > 0, out[n] = acc]], {n, lo + imin, Kx}];
   out];
(* x166b: every term type that specRhsA does not implement ("prod" of x111_factspec, "2fe" of x111_box1b, any later tag) goes through
   specRhs, which carries the whole handler chain; x166 only routed "prod", and "2fe" terms fell into the Euler branch unevaluated (F22). *)
fastTermQ[tm_] := tm[[2]] === None || ! (ListQ[tm[[2]]] && StringQ[tm[[2, 1]]]) || MemberQ[{"mf", "t3", "2f"}, tm[[2, 1]]];
specRhsA[sp_, lam_, k_, spv_, Kx_] := If[KeyExistsQ[sp, "kite"] || KeyExistsQ[sp, "kiteS"] || KeyExistsQ[sp, "twinRhs"] || ! AllTrue[sp["terms"], fastTermQ] || storeGet[KeyTake[sp, {"sj", "sidx", "cls", "aexp"}], Kx] =!= None, exToA[specRhs[sp, lam, k, spv, Kx], Kx],
   Module[{nrm = Sin[Pi sp["aexp"]]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k},
    Select[Merge[Function[tm, With[{pre = nrm tm[[1]]}, With[{kin = Max[0, Kx - lowOrdS[pre]]}, Which[
          tm[[2]] === None, exToA[Normal[Series[pre, {eps, 0, Kx}]], Kx],
          tm[[2, 1]] === "mf", fastConvA[pre, multiFoldSeries[tm[[2, 2]], tm[[2, 3]], kin, tm[[2, 4]]], -5, Kx, G1c -> G1],
          tm[[2, 1]] === "t3", fastConvA[pre, t3Series[tm[[2, 2]], tm[[2, 3]], tm[[2, 4]], tm[[2, 5]], tm[[2, 6]], tm[[2, 7]], tm[[2, 8]], kin], -3, Kx, {}],
          tm[[2, 1]] === "2f", fastConvA[pre, twoFoldSeries[tm[[2, 2]], tm[[2, 3]], kin], -1, Kx, G1c -> G1],
          True, With[{eu = tm[[2]]}, fastConvA[pre, eulTop[eu, kin], -3, Kx, {}]]]]]] /@ sp["terms"], aAdd],
     Length[#] > 0 &]]];
(* x166y9: box1 rows (closed four-corner form, x244) on word vectors.  b1Rhs built nrm pre Sum eps^o Sum c G1[w] as one expression, took
   Normal[Series[...]] of it, and exToA expanded it again: hours per row (the word integrals themselves take seconds, x244e stamps).
   Here the eps series of nrm pre (a few terms) is convolved with the order-by-order word vectors of b1Int (fastConvA), as for the other terms. *)
b1RhsA[sp_, lam_, k_, spv_, Kx_] := Module[{S, T, M, E23, ea, eb, R, pre, nrm, kin, iv, o1},
   {S, T, M, E23, ea, eb, R, pre} = sp["box1"];
   nrm = Sin[Pi sp["aexp"]]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k;
   kin = Max[0, Kx - lowOrdS[nrm pre]];
   iv = b1Int[S, T, M, E23, ea, eb, R, kin];
   If[Length[iv] == 0, Return[<||>, Module]];
   o1 = Min[Keys[iv]];
   fastConvA[nrm pre, Table[Lookup[iv, o, <||>], {o, o1, Max[Keys[iv]]}], o1 - 1, Kx, {}]];
DownValues[specRhsA0] = DownValues[specRhsA] /. specRhsA -> specRhsA0; Clear[specRhsA];
specRhsA[sp_, lam_, k_, spv_, Kx_] := If[KeyExistsQ[sp, "box1"] && ! KeyExistsQ[sp, "kite"] && ! KeyExistsQ[sp, "kiteS"] && ! KeyExistsQ[sp, "twinRhs"] &&
    Length[sp["terms"]] == 2 && AllTrue[sp["terms"], fe2Q] && ! MemberQ[args, "nob1"] && storeGet[KeyTake[sp, {"sj", "sidx", "cls", "aexp"}], Kx] === None,
   With[{r = Catch[b1RhsA[sp, lam, k, spv, Kx]]}, If[StringQ[r], Print["box1: ", r, " -> 2fe path"]; specRhsA0[sp, lam, k, spv, Kx], b1Stat["closed"]++; r]],
   specRhsA0[sp, lam, k, spv, Kx]];
aToEx[a_Association] := Total[Append[KeyValueMap[Function[{n, ws}, eps^n Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, ws]]], a], 0]];
(* x166y: shard mode - the needed expensive rows i, i+n, ... into the deep store, then stop *)
If[shardA =!= None, Module[{ex = Select[need, costOf[#] == 2 && allRows[[#, 3]] =!= 0 && KeyExistsQ[allRows[[#, 3]], "sj"] && KeyExistsQ[allRows[[#, 3]], "sidx"] &], mine},
   With[{q = Select[args, StringStartsQ[#, "only="] &]}, If[q =!= {}, With[{ol = With[{p = StringSplit[#, ":"]}, {ToExpression[p[[1]]], p[[2]]}] & /@ StringSplit[StringDrop[q[[1]], 5], ","]},
      ex = Select[ex, MemberQ[ol, allRows[[#, 1, 2 ;; 3]]] &]]]];   (* x166y3: only the listed rows {m, cls} *)
   mine = If[shardA[[1]] + 1 > Length[ex], {}, ex[[shardA[[1]] + 1 ;; ;; shardA[[2]]]]];
   stamp["shard ", shardA[[1]], "/", shardA[[2]], ": ", Length[mine], " of ", Length[ex], " expensive needed rows: ", InputForm[allRows[[mine, 1]]]];
   Do[Module[{sp = allRows[[r, 3]], Kr = K + Max[0, rOrd[[r]]] + sh, file, old, tt},
      file = odir <> "keyval/vcd/" <> fam <> "_" <> StringRiffle[ToString /@ sp["sidx"], "."] <> "_" <> ToString[sp["sj"]] <> ".m";
      old = If[FileExistsQ[file], Get[file], <|"K" -> -99|>];
      If[old["K"] >= Kr, stamp["   ", InputForm[allRows[[r, 1]]], ": in the deep store at K = ", old["K"]]; Continue[]];
      tt = AbsoluteTiming[If[KeyExistsQ[sp, "terms"] && ! KeyExistsQ[sp, "kite"] && ! KeyExistsQ[sp, "kiteS"] && ! KeyExistsQ[sp, "twinRhs"],
          aToEx[specRhsA[sp, sp["lam"], sp["k"], 1, Kr]], Expand[specRhs[sp, sp["lam"], sp["k"], 1, Kr]]]];   (* x166y4: the word-vector path *)
      With[{tmp = file <> ".tmp" <> ToString[$ProcessID]}, Put[<|"fam" -> fam, "idx" -> sp["sidx"], "j" -> sp["sj"], "cls" -> sp["cls"], "lam" -> sp["lam"], "k" -> sp["k"],
          "aexp" -> sp["aexp"], "K" -> Kr, "time" -> tt[[1]], "method" -> "x166y4", "value" -> tt[[2]]|>, tmp]; RenameFile[tmp, file, OverwriteTarget -> True]];
      stamp["   ", InputForm[allRows[[r, 1]]], ": ", Round[tt[[1]]], " s, ", LeafCount[tt[[2]]], " leaves, K = ", Kr]], {r, mine}];
   stamp["shard done"]; Exit[0]]];
aWords[x_] := Union[Flatten[Keys /@ Cases[x, _Association, Infinity], 1]];
numA[a_Association] := Total[Append[KeyValueMap[numV[#2] If[#1 === {}, 1, g1v[G1[#1]]] &, a], 0]];
solveA[selx_] := Module[{Li = Inverse[L0[[selx]]], out = {}},
   Do[With[{rhsk = Table[aAdd[Join[{rcE[[i, k - kmin + 1]]}, Flatten[Table[If[LcE[[i, j + 1, p]] === 0, {}, {aScale[-LcE[[i, j + 1, p]], out[[k - j - kmin + 1, p]]]}],
           {j, 1, k - kmin}, {p, d}], 2]]], {i, selx}]},
      AppendTo[out, Table[aAdd[Join[{<||>}, Table[aScale[Li[[q, r]], rhsk[[r]]], {r, Length[selx]}]]], {q, d}]]], {k, kmin, K}]; out];
rhsF = If[assoc, specRhsA, specRhs];
(* x166y7: every row under CheckAbort and Catch (tagged and untagged), with its timing; an abort or uncaught throw in a row stopped F36
   silently (exit 0, nothing printed, twice at the same place) *)
SetAttributes[rowG, HoldRest];
rowDesc[i_] := {InputForm[allRows[[i, 1]]], If[allRows[[i, 3]] =!= 0 && KeyExistsQ[allRows[[i, 3]], "terms"],
    InputForm[Tally[If[#[[2]] === None, "Gamma", If[ListQ[#[[2]]] && StringQ[#[[2, 1]]], #[[2, 1]], "euler"]] & /@ allRows[[i, 3]]["terms"]]],
    If[allRows[[i, 3]] === 0, 0, Keys[allRows[[i, 3]]]]]};
rowG[i_, ex_] := Module[{ok = False, r, tt},
   tt = AbsoluteTiming[CheckAbort[Catch[Catch[r = ex; ok = True, _, (Print["THROW (tagged) in row ", rowDesc[i], ": ", InputForm[{##}]]; Exit[9]) &]],
      (Print["ABORT in row ", rowDesc[i]]; Exit[9])]];
   If[! ok, Print["THROW in row ", rowDesc[i], ": ", InputForm[tt[[2]]]]; Exit[9]];
   If[tt[[1]] > 20, stamp["   row ", rowDesc[i][[1]], ": ", Round[tt[[1]]], " s"]]; r];
rhsS = Table[rowG[i, If[allRows[[i, 3]] === 0 || ! MemberQ[need, i] || MemberQ[args, "b1chk"] || AnyTrue[args, StringStartsQ[#, "euchk="] &], If[assoc, <||>, 0], If[lazyN =!= None && costOf[i] == 2,
     With[{tt = AbsoluteTiming[rhsF[allRows[[i, 3]], allRows[[i, 3]]["lam"], allRows[[i, 3]]["k"], spv, K + Max[0, rOrd[[i]]] + sh]]},
      stamp["   expensive row ", InputForm[allRows[[i, 1]]], ": ", Round[tt[[1]]], " s", If[assoc, ", " <> ToString[Length[aWords[{tt[[2]]}]]] <> " words", ""]]; tt[[2]]],
     rhsF[allRows[[i, 3]], allRows[[i, 3]]["lam"], allRows[[i, 3]]["k"], spv, K + Max[0, rOrd[[i]]] + sh]]]], {i, nr}];
stamp["right-hand sides expanded; store hits ", storeHits, ", misses ", storeMiss];
If[assoc, rhsA = Table[KeyMap[# - rOrd[[i]] &, rhsS[[i]]], {i, nr}]; rhsN = Table[If[Length[rhsA[[i]]] == 0, 0, 1], {i, nr}];
  kmin = Min[Append[Flatten[Keys /@ rhsA], 0]],
  rhsN = Table[Expand[rhsS[[i]] eps^-rOrd[[i]]], {i, nr}];
  Do[With[{new = Table[Expand[(tr[[2, q]] . rhsN)/eps], {q, Length[tr[[1]]]}]}, Do[rhsN[[tr[[1, q]]]] = new[[q]], {q, Length[tr[[1]]]}]], {tr, trans}];
  kmin = Min[Append[Table[lowOrd[rhsN[[i]]], {i, nr}], 0]]];
(* x166x: shifted rows on word vectors: rhs_piv = (W_q . rhs)/eps, W_q constant *)
shiftA[w_, ra_] := Module[{sup = Flatten[Position[w, x_ /; x =!= 0, {1}, Heads -> False]], out = <||>},
   Do[With[{acc = aAdd[Join[{<||>}, Table[aScale[w[[r]], Lookup[ra[[r]], o, <||>]], {r, sup}]]]}, If[Length[acc] > 0, out[o - 1] = acc]],
    {o, Union[Flatten[Keys /@ ra[[sup]]]]}]; out];
(* x166y10: with option factor the shift runs on row placeholders.  A shifted row is linear in the unshifted rows, (W_q . rows)/eps, and the
   factored solve sees one placeholder per row and order, so each unshifted row at order o is one pseudo-word {"ROWB", i, o} with
   coefficient 1, the shift combines these (a few terms), and the word vectors stay as computed (rhsB).  The shift on the full word
   vectors expanded every coefficient of 10^5-10^6 words for every shifted row and order: F37 > 2.7 h there.  Exact form in keyval/rho:
   row key = Sum w G1[{"RHO", tag, "b", i, o}], base key = the word sum of row i at order o. *)
pseudoQ = assoc && sh > 0 && MemberQ[args, "factor"];
If[assoc && sh > 0, stamp["shift: ", Length[trans], " elimination steps, ", Total[Length[#[[1]]] & /@ trans], " shifted rows", If[pseudoQ, " (on row placeholders)", ""]];
  If[pseudoQ, rhsB = rhsA; rhsA = Table[Association[Table[o -> <|{"ROWB", i, o} -> 1|>, {o, Keys[rhsB[[i]]]}]], {i, nr}]];
  Do[With[{new = Table[shiftA[tr[[2, q]], rhsA], {q, Length[tr[[1]]]}]}, Do[rhsA[[tr[[1, q]]]] = new[[q]], {q, Length[tr[[1]]]}]], {tr, trans}];
  rhsN = Table[If[Length[rhsA[[i]]] == 0, 0, 1], {i, nr}]; kmin = Min[Append[Flatten[Keys /@ rhsA], 0]]; stamp["shift done"]];
okR = Select[Range[nr], vN[[#]] >= K - kmin && MemberQ[need, #] &];   (* rows exact through the orders used *)
If[Length[okR] < nr, Print["rows not exact through eps^", K - kmin, " (not used): ", InputForm[allRows[[Complement[Range[nr], okR], 1]]]]];
If[MatrixRank[(lead /@ rowsL)[[okR]]] < d, Print["rank lost by the exactness cut"]; Exit[3]];
Lc = Table[Transpose[Table[ordList[rowsL[[i, c]], 0, K - kmin], {c, d}]], {i, nr}];   (* Lc[[i, j+1]] = row i at eps^j *)
rc = If[assoc, Table[Table[Lookup[rhsA[[i]], j, <||>], {j, kmin, K}], {i, nr}],
   Table[If[rhsN[[i]] === 0, ConstantArray[0, K - kmin + 1], ordList[rhsN[[i]], kmin, K]], {i, nr}]];
L0 = Lc[[All, 1]];
If[! FreeQ[L0, IW | G1], Print["note: the leading matrix contains words (shifted pinch rows): c is rational, not linear, in the words"]];
stamp["kmin = ", kmin];
sel = {}; Do[If[MatrixRank[L0[[Append[sel, i]]]] > Length[sel], AppendTo[sel, i]], {i, If[MemberQ[args, "pinchlast"] || MemberQ[args, "pinchmin"],
    (* x110r option pinchlast: region and census-zero rows first, pinch rows only for the directions they leave free *)
    Join[Select[okR, allRows[[#, 1, 1]] =!= "pinch" &], Select[okR, allRows[[#, 1, 1]] === "pinch" &]],
    Join[Select[okR, rhsN[[#]] === 0 &], Select[okR, rhsN[[#]] =!= 0 &]]]}];
(* x166y17 (2026-12-15, notes item 244(t)): option raycheck - the class -1 region rows of kite masters (ray specs, item 199) are only checks:
   the selection uses the other rows (region, region-log, zero); the ray rows are printed with rhs and row.c. *)
If[MemberQ[args, "raycheck"], With[{rayR = Select[okR, allRows[[#, 1, 1]] === "region" && IntegerQ[allRows[[#, 1, 2]]] && kiteQ[allRows[[#, 1, 2]]] && ToString[allRows[[#, 1, 3]]] === "-1" &]},
   sel = {}; Do[If[MatrixRank[L0[[Append[sel, i]]]] > Length[sel], AppendTo[sel, i]], {i, Join[Select[Complement[okR, rayR], rhsN[[#]] === 0 &], Select[Complement[okR, rayR], rhsN[[#]] =!= 0 &]]}];
   stamp["raycheck: ", Length[rayR], " ray rows only checked (", InputForm[allRows[[rayR, 1]]], "); rank without them ", Length[sel], " of ", d];
   If[Length[sel] < d, Print["raycheck: rank deficient without the ray rows"]; Exit[3]]]];
sel = Take[sel, d]; numSolve = MemberQ[args, "numsolve"];
If[MemberQ[args, "pinchmin"], With[{drop = Select[okR, allRows[[#, 1, 1]] === "pinch" && ! MemberQ[sel, #] &]},
   okR = Complement[okR, drop]; stamp["pinchmin: pinch rows used ", InputForm[allRows[[Select[sel, allRows[[#, 1, 1]] === "pinch" &], 1]]], "; dropped ", Length[drop]]]];
(* x166w: gEvalC from x200f_transport.wls *)
gEvalC[targets_List, prec_] := Module[{wp = prec + 20, words, lets, A, has1, xend, vals, c, r, d, K, ser, g, h, a, rho, ym, Lm, fr, f, u, Jr, cw, val, kap, q, tP, sc, sn, send, dd},
   words = SortBy[Union[Flatten[Table[Drop[w, k], {w, targets}, {k, 0, Length[w]}], 1]], Length];
   lets = Union[Flatten[words]];
   If[AnyTrue[words, # =!= {} && Last[#] === 0 &], Print["FAIL gEvalC: trailing zero ", InputForm[lets]]; Abort[]];
   A = N[lets, wp]; has1 = MemberQ[lets, 1];
   kap = Min[1/4, Min[Append[Abs[Im[Select[A, 0 < Re[#] < 1 && Im[#] != 0 &]]]/2, 1]]]; q = Sqrt[1 + kap^2];   (* exact 1/4 or at precision wp *)
   tP[x_] := x + I kap x (1 - x);
   rho = If[has1, Min[Abs[1 - #] & /@ N[DeleteCases[lets, 1], wp]], 0];
   send = If[has1, 1 - rho/(2 q), N[1, wp]];
   vals = Association[# -> If[# === {}, N[1, wp], N[0, wp]] & /@ words]; c = N[0, wp]; sc = N[0, wp];
   While[sc < send,
    r = Min[Abs[c - #] & /@ If[sc == 0, DeleteCases[A, x_ /; x == 0], A]]; sn = Min[sc + r/(2 q), send]; dd = tP[sn] - c; d = Abs[dd];
    K = Ceiling[wp Log[10]/Log[r/d]] + 5;
    ser = Association[{} -> Join[{N[1, wp]}, ConstantArray[0, K]]];
    Do[If[w =!= {}, a = First[w]; h = ser[Rest[w]]; g = ConstantArray[0, K + 1]; g[[1]] = vals[w];
       If[sc == 0 && a === 0, Do[g[[k + 1]] = h[[k + 1]]/k, {k, 1, K}],          (* x G' = G_rest at the origin *)
        Do[g[[k + 2]] = (h[[k + 1]] - k g[[k + 1]])/((k + 1) (c - a)), {k, 0, K - 1}]];
       ser[w] = g; vals[w] = g . (dd^Range[0, K])], {w, words}];
    sc = sn; c = tP[sc]];
   If[! has1, Return[vals[#] & /@ targets]];
   xend = c; K = Ceiling[wp Log[10]/Log[2]] + 5; ym = xend - 1; Lm = Log[1 - xend];
   fr = Association[{} -> {Join[{N[1, wp]}, ConstantArray[0, K]]}]; cw = Association[{} -> 1];
   Do[If[w =!= {}, a = First[w]; r = fr[Rest[w]]; Jr = Length[r] - 1;
      If[a =!= 1,
       u = ConstantArray[0, {Jr + 1, K + 1}];
       Do[u[[j + 1, k + 1]] = (r[[j + 1, k]] - u[[j + 1, k]])/(1 - a), {j, 0, Jr}, {k, 1, K}];
       f = ConstantArray[0, {Jr + 2, K + 1}];
       Do[f[[j + 1, k + 1]] = (u[[j + 1, k + 1]] - (j + 1) f[[j + 2, k + 1]])/k, {j, Jr, 0, -1}, {k, 1, K}];
       f = Most[f],
       f = ConstantArray[0, {Jr + 3, K + 1}];
       Do[f[[j + 2, 1]] = r[[j + 1, 1]]/(j + 1), {j, 0, Jr}];
       Do[f[[j + 1, k + 1]] = ((If[j <= Jr, r[[j + 1, k + 1]], 0]) - (j + 1) f[[j + 2, k + 1]])/k, {j, Jr + 1, 0, -1}, {k, 1, K}];
       f = Most[f]];
      val = Sum[Lm^j (f[[j + 1]] . (ym^Range[0, K])), {j, 0, Length[f] - 1}];
      f[[1, 1]] = vals[w] - val; cw[w] = f[[1, 1]]; fr[w] = f], {w, words}];
   cw[#] & /@ targets];
(* numerical values: G1 by gplNum, IW by the word ODE (pinch rows) *)
parK = Max[0, With[{c = Environment["SLURM_CPUS_PER_TASK"]}, If[StringQ[c], ToExpression[c], 1]] - 1];   (* x166z *)
wvPart[gs_] := Module[{reg = Association[Table[g -> gclean[regG[g[[1]]]], {g, gs}]], vals},
   vals = With[{need = DeleteCases[Union[Flatten[Keys /@ Values[reg], 1]], {}]}, Association[Thread[need -> gEvalC[need, 25]]]];
   Association[Table[g -> Chop[Total[KeyValueMap[#2 If[#1 === {}, 1, vals[#1]] &, reg[g]]], 10^-25], {g, gs}]]];
(* x166z5: shared word-value table.  The words G(a_1..a_n; 1) of all families share one alphabet; every step-4 file stores its words at
   ~42 digits (keyval/g1tab/<F>.m, copied by x249_g1tab.py: 159386 distinct words, 95-100 % of a family's words).  A word found there is
   taken from it, only the others are computed (gEvalC, chunks in parallel).  Check: 60 table words recomputed; if one differs by more
   than 10^-20 the table is not used. *)
g1tabLoad[] := If[! ValueQ[g1cache], With[{fs = FileNames["*.m", odir <> "keyval/g1tab"]},
     g1cache = Merge[Get /@ fs, Last[SortBy[#, Precision]] &]; stamp["shared word table: ", Length[g1cache], " words from ", Length[fs], " step-4 files"]]];
wvCompute[gs_] := If[gs === {}, <||>, If[parK < 1 || Length[gs] < 2000, wvPart[gs],
     If[Length[Kernels[]] == 0, LaunchKernels[parK]; DistributeDefinitions[wvPart]];
     Join @@ ParallelMap[wvPart, Partition[Sort[gs], UpTo[Ceiling[Length[gs]/parK]]], Method -> "FinestGrained"]]];   (* x166z: chunks in parallel *)
wvAll[gs_] := Module[{hit, miss, chk, dv},
   g1tabLoad[];
   hit = Select[gs, NumberQ[Lookup[g1cache, #, None]] && Precision[g1cache[#]] >= 25 &]; miss = Complement[gs, hit];
   chk = RandomSample[hit, Min[60, Length[hit]]];
   dv = If[chk === {}, 0, With[{f = wvPart[chk]}, Max[Abs[N[Lookup[f, chk] - Lookup[g1cache, chk], 30]]/Max[1, Abs[N[Lookup[g1cache, chk], 30]]]]]];   (* x166z7: relative *)
   stamp["word values: ", Length[hit], " from the shared table (", Length[chk], " recomputed: max difference ", ScientificForm[N[dv, 3], 3], "), ", Length[miss], " computed"];
   If[dv > 10^-15, stamp["   shared table disagrees: all words computed"]; hit = {}; miss = gs];
   Join[AssociationThread[hit -> Lookup[g1cache, hit]], wvCompute[miss]]];
wordVals[exprs_] := (g1s = Union[Cases[exprs, G1[_], Infinity]];
   hjs = Select[g1s, MatchQ[#, G1[{"HJ", __}]] &]; g1s = Complement[g1s, hjs];
   g1v = wvAll[g1s];
   g1v = Join[g1v, hjVals[hjs]];
   stamp["GPL values: ", Length[g1s], " words, ", Length[hjs], " transport coefficients"];
   iws = Union[Cases[exprs, IW[_], Infinity]];
   If[iws =!= {}, Module[{forms = pinchData["forms"], nf, allw, L, idx, lk, rk, sg, dlf, rhsF, vend},
   nf = Length[forms]; allw = Union[Flatten[Table[Drop[w, j], {w, iws /. IW[w_] :> w}, {j, 0, Length[w] - 1}], 1]];
   L = Length[allw]; idx = Association[Thread[allw -> Range[L]]];
   lk = Table[First[w] + 1, {w, allw}]; rk = Table[If[Length[w] == 1, 1, idx[Rest[w]] + 1], {w, allw}];
   sg = Sign[N[yp - yb]];
   dlf = Function[Evaluate[tt], Evaluate[Prepend[Table[sg D[Log[forms[[f]]], y] /. y -> yb + sg tt, {f, nf}], 1/tt]]];
   rhsF[t_?NumericQ, vv_?VectorQ] := dlf[t][[lk]] Prepend[vv, 1][[rk]];
   vend = NDSolveValue[{vv'[yy] == rhsF[yy, vv[yy]], vv[10^-25] == ConstantArray[0, L]}, vv[N[sg (yp - yb), 60] - 10^-22], {yy, 10^-25, N[sg (yp - yb), 60] - 10^-22},
     WorkingPrecision -> 30, PrecisionGoal -> 20, AccuracyGoal -> 25, MaxSteps -> 10^6, Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   iwv = Association[Table[IW[allw[[k]]] -> vend[[k]], {k, L}]]], iwv = <||>]);
numV[x_] := N[x /. g1v /. iwv /. iwvB, 20];
(* x166y2 option b1chk: the closed-form box rows (x244_box1c.m) against the stored values, then stop *)
(* x166y4 option euchk=<m>: the first Euler term of the first expensive row of master m by holo and by eulerSeries, numerically *)
With[{o = Select[args, StringStartsQ[#, "euchk="] &]}, If[o =!= {}, Module[{m0 = ToExpression[StringDrop[o[[1]], 6]], i0, sp, Kr, tm, t1, t2, e1, e2},
    i0 = SelectFirst[Range[nr], allRows[[#, 1, 2]] === m0 && allRows[[#, 3]] =!= 0 && KeyExistsQ[allRows[[#, 3]], "terms"] &, None];
    sp = allRows[[i0, 3]]; Kr = K + Max[0, rOrd[[i0]]] + sh;
    tm = SelectFirst[sp["terms"], ListQ[#[[2]]] && ! StringQ[#[[2, 1]]] &];
    stamp["euchk: row ", InputForm[allRows[[i0, 1]]], " term ", InputForm[tm[[2, {1, 2, 3, 4, 6}]]], " K ", Kr];
    t1 = AbsoluteTiming[aToEx[specRhsA[Append[KeyDrop[sp, {"sj", "sidx"}], "terms" -> {tm}], sp["lam"], sp["k"], 1, Kr]]];
    t2 = AbsoluteTiming[Block[{args = Append[args, "noeuh"]}, aToEx[specRhsA[Append[KeyDrop[sp, {"sj", "sidx"}], "terms" -> {tm}], sp["lam"], sp["k"], 1, Kr]]]];
    e1 = Expand[t1[[2]]]; e2 = Expand[t2[[2]]];
    stamp["   holo ", Round[t1[[1]], 0.1], " s, ", LeafCount[e1], " leaves; eulerSeries ", Round[t2[[1]], 0.1], " s, ", LeafCount[e2], " leaves"];
    wordVals[{e1, e2}];
    stamp["   {order, holo, holo - eulerSeries}: ", InputForm[Table[{q, numV[Coefficient[e1, eps, q]], numV[Coefficient[e1, eps, q] - Coefficient[e2, eps, q]]},
       {q, Min[Exponent[e1, eps, Min], Exponent[e2, eps, Min]], Kr}]]];
    Exit[0]]]];
If[MemberQ[args, "b1chk"], Module[{rows = Select[Range[nr], allRows[[#, 3]] =!= 0 && KeyExistsQ[allRows[[#, 3]], "box1"] &]},
   With[{q = Select[args, StringStartsQ[#, "b1only="] &]}, If[q =!= {}, With[{ml = ToExpression /@ StringSplit[StringDrop[q[[1]], 7], ","]},
      rows = Select[rows, MemberQ[ml, allRows[[#, 1, 2]]] &]]]];   (* x166y5: only these masters *)
   stamp["b1chk: ", Length[rows], " box1 rows: ", InputForm[allRows[[rows, 1]]]];
   Do[Module[{sp = allRows[[r, 3]], Kr = K + Max[0, rOrd[[r]]] + sh, old, new, tt, dv},
      old = storeGet[KeyTake[sp, {"sj", "sidx", "cls", "aexp"}], Kr];
      tt = AbsoluteTiming[Catch[aToEx[b1RhsA[sp, sp["lam"], sp["k"], 1, Kr]]]];   (* x166y9: the word-vector path *)
      If[StringQ[tt[[2]]], stamp["   ", InputForm[allRows[[r, 1]]], ": refused: ", tt[[2]]]; Continue[]];
      new = Expand[tt[[2]]];
      stamp["   ", InputForm[allRows[[r, 1]]], ": closed form ", Round[tt[[1]], 0.1], " s, ", LeafCount[new], " leaves, ", Length[Union[Cases[new, G1[_], Infinity]]],
       " words; stored: ", old =!= None];
      If[old =!= None, With[{ov = Expand[storeRhs[old, sp["lam"], sp["k"], 1, Kr]]}, wordVals[{new, ov}];
        dv = Table[{o, numV[Coefficient[new, eps, o]], numV[Coefficient[new, eps, o] - Coefficient[ov, eps, o]]}, {o, Min[Exponent[new, eps, Min], Exponent[ov, eps, Min]], Kr}];
        stamp["      {order, closed form, closed - stored}: ", InputForm[dv]]]]], {r, rows}];
   Exit[0]]];
(* x110s option numsolve: the words are evaluated first and the solve and the checks run in floating point (20 digits). The symbolic
   inverse of a leading matrix with words (shifted pinch rows) has coefficients ~10^57 that cancel only exactly, so with 20-digit word
   values its numbers are meaningless (F88: zeros of accuracy -57). The exact c then still has to be reconstructed. *)
If[numSolve, wordVals[{Lc[[okR]], rc[[okR]]}]; Lc = numV[Lc]; rc = numV[rc]; L0i = Inverse[Lc[[sel, 1]]], L0i = Inverse[L0[[sel]]]];
If[numSolve && MemberQ[args, "accdbg"],   (* diagnosis: lowest accuracy of the numerical entries, per row type and order; largest word values *)
  Print["   word values: G1 max |.| ", N[Max[Append[Abs[Values[g1v]], 0]], 4], ", min accuracy ", N[Min[Append[Accuracy /@ Values[g1v], Infinity]], 4],
   "; IW max |.| ", N[Max[Append[Abs[Values[iwv]], 0]], 4], ", min accuracy ", N[Min[Append[Accuracy /@ Values[iwv], Infinity]], 4]];
  Do[With[{rows = Select[Range[nr], allRows[[#, 1, 1]] === ty &]}, If[rows =!= {},
     Print["   ", ty, " rows: min accuracy per order of Lc ", Table[N[Min[Accuracy /@ Flatten[Lc[[rows, j]]]], 4], {j, Length[Lc[[1]]]}],
      "; of rc ", Table[N[Min[Accuracy /@ Flatten[rc[[rows, j]]]], 4], {j, Length[rc[[1]]]}],
      "; max |Lc| per order ", Table[N[Max[Abs[Flatten[Lc[[rows, j]]]]], 3], {j, Length[Lc[[1]]]}]]]], {ty, {"region", "zero", "pinch"}}];
  With[{bad = Select[Keys[iwv], Accuracy[iwv[#]] < 10 &]}, Print["   IW words with accuracy < 10: ", Length[bad], " e.g. ", InputForm[Take[bad, UpTo[5]]], " values ", N[Take[iwv /@ bad, UpTo[5]], 4]]]];
(* x166z3 option ncoef=<digits> (notes item 242(af)): the coefficients of the word vectors that are not (Gaussian) rationals - products of
   the transcendental constants of the row prefactors - as numbers of that precision.  The exact recursion c_k = L0^-1 (r_k - Sum L_j c_(k-j))
   re-expands them at every order (F24: LeafCount x4 per order, > 5 h); every later use of c substitutes numbers (x200, x239). The words
   stay exact, L0 stays exact (rational). *)
ncd = With[{q = Select[args, StringStartsQ[#, "ncoef="] &]}, If[q === {}, 0, ToExpression[StringDrop[q[[1]], 6]]]];
(* x166z5: only the constant atoms are made numeric; the words G1, IW, IWB are replaced by placeholders first and restored after, so
   their letters stay exact (x166z3 applied N to the whole coefficient: letters became 1.`12, the words lost their values). *)
numRule = a_?(NumericQ[#] && ! NumberQ[#] && Precision[#] === Infinity &) :> N[a, ncd];   (* maximal exact non-rational constant subexpression *)
nC[x_Association] := Map[nC, x];   (* word vector: coefficients only, the keys (letters) stay exact *)
nC[x_] := Which[MatchQ[x, _Integer | _Rational | Complex[_Integer | _Rational, _Integer | _Rational]], x,
   FreeQ[x, G1 | IW | IWB], x /. numRule,
   True, Module[{ks = Union[Cases[x, (G1 | IW | IWB)[_], Infinity]], ph},
     ph = Array[wPH, Length[ks]]; ((x /. Dispatch[Thread[ks -> ph]]) /. numRule) /. Dispatch[Thread[ph -> ks]]]];
(* x166z6 option factor (notes item 243(a)): c is linear in the row values, c_k = Sum P_k[i, k'] rho[i, k'], with P built from L0^-1 and the
   row coefficients Lc only.  The solve runs on placeholders rho = G1[{"RHO", tag, i, k}] (one per row and order), so P is small and exact;
   the exact row values (word sums with the store hits and HJ) are kept unexpanded in keyval/rho/<tag>.m, their numbers (40 digits) enter
   the word table "G1" like the HJ, and x202, x200, x239 use c unchanged.  The constants of Lc are written canonically: Log of a rational
   as a sum over prime logarithms, a rational square root as rational times the root of a square-free integer (no hidden zeros). *)
facQ = MemberQ[args, "factor"]; tagF = fam <> suf;
canonLog[r_] := Which[r == 1, 0, r < 0, canonLog[-r] + I Pi,
   True, Total[(#[[2]] Log[#[[1]]]) & /@ FactorInteger[Numerator[r]]] - If[Denominator[r] == 1, 0, Total[(#[[2]] Log[#[[1]]]) & /@ FactorInteger[Denominator[r]]]]];
canonSqrt[r_] := Module[{nd = Numerator[r] Denominator[r], fi, a, f}, fi = If[Abs[nd] == 1, {}, FactorInteger[Abs[nd]]];
   a = Times @@ (#[[1]]^Quotient[#[[2]], 2] & /@ fi); f = Times @@ (#[[1]]^Mod[#[[2]], 2] & /@ fi);
   (a/Denominator[r]) If[f == 1, 1, Sqrt[f]] If[nd < 0, I, 1]];
canonRules = {Log[r_?(MatchQ[#, _Integer | _Rational] &)] :> canonLog[r],
   Power[r_?(MatchQ[#, _Integer | _Rational] &), h_Rational /; Denominator[h] == 2] :> r^(h - 1/2) canonSqrt[r]};
canonC[x_] := If[FreeQ[x, G1 | IW | IWB], Expand[x /. canonRules], Module[{ks = Union[Cases[x, (G1 | IW | IWB)[_], Infinity]], ph},
    ph = Array[wPH, Length[ks]]; Expand[(x /. Dispatch[Thread[ks -> ph]]) /. canonRules] /. Dispatch[Thread[ph -> ks]]]];
If[assoc, LcE = Which[facQ, Map[canonC, Lc, {3}], ncd > 0, Map[nC, Lc, {3}], True, Lc]; rcE = If[ncd > 0 && ! facQ, Map[Function[a, Map[nC, a]], rc, {2}], rc];
  If[ncd > 0 && ! facQ, stamp["x166z3: non-rational coefficients at ", ncd, " digits"]];
  If[facQ, rcP = Table[If[Length[rcE[[i, kk]]] == 0, <||>, <|{} -> G1[{"RHO", tagF, i, kk + kmin - 1}]|>], {i, Length[rcE]}, {kk, Length[rcE[[i]]]}];
   stamp["x166z6: solve on row placeholders (", Count[rcP, _Association?(Length[#] > 0 &), {2}], "), constants of Lc canonical, LeafCount Lc ", LeafCount[LcE]]];
  csA = If[facQ, Block[{rcE = rcP}, solveA[sel]], solveA[sel]];
  stamp["solved orders ", kmin, " .. ", K, " (word vectors, ", Length[aWords[{csA}]], " words in c); rows used ", InputForm[allRows[[sel, 1]]]];
  wordVals[If[pseudoQ, {G1 /@ DeleteCases[aWords[Values /@ rhsB], {}], Values /@ Flatten[Values /@ rhsB], LcE[[okR]]},
    {G1 /@ DeleteCases[aWords[{rcE[[okR]], If[facQ, {}, csA]}], {}], Values /@ Cases[{rcE[[okR]], If[facQ, {}, csA]}, _Association, Infinity], LcE[[okR]]}]];
  If[facQ, Module[{rx = <||>, rv = <||>, bk},
     bk[r_, o_] := G1[{"RHO", tagF, "b", r, o}];
     If[pseudoQ, Do[Do[rx[bk[i, o]] = Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, rhsB[[i]][o]]];
          rv[bk[i, o]] = Total[KeyValueMap[N[#2 /. g1v /. iwv /. iwvB, 40] If[#1 === {}, 1, g1v[G1[#1]]] &, rhsB[[i]][o]]], {o, Keys[rhsB[[i]]]}], {i, nr}];
       g1v = Join[g1v, Association[KeyValueMap[G1[{"ROWB", #1[[1, 4]], #1[[1, 5]]}] -> #2 &, rv]]];
       stamp["x166y10: ", Length[rv], " base row values"]];
     Do[If[Length[rcE[[i, kk]]] > 0, With[{key = G1[{"RHO", tagF, i, kk + kmin - 1}]},
         If[pseudoQ,
          rx[key] = Total[KeyValueMap[#2 bk[#1[[2]], #1[[3]]] &, rcE[[i, kk]]]];
          rv[key] = Total[KeyValueMap[N[#2 /. g1v /. iwv /. iwvB, 40] rv[bk[#1[[2]], #1[[3]]]] &, rcE[[i, kk]]]],
          rx[key] = Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, rcE[[i, kk]]]];
          rv[key] = Total[KeyValueMap[N[#2 /. g1v /. iwv /. iwvB, 40] If[#1 === {}, 1, g1v[G1[#1]]] &, rcE[[i, kk]]]]]]], {i, Union[sel, okR]}, {kk, Length[rcE[[i]]]}];
     If[! DirectoryQ[odir <> "keyval/rho"], CreateDirectory[odir <> "keyval/rho"]];
     Put[rx, odir <> "keyval/rho/" <> tagF <> ".m.tmp"]; RenameFile[odir <> "keyval/rho/" <> tagF <> ".m.tmp", odir <> "keyval/rho/" <> tagF <> ".m", OverwriteTarget -> True];
     g1v = Join[g1v, rv]; stamp["x166z6: ", Length[rv], " row values (exact in keyval/rho/", tagF, ".m), min precision ", Min[Append[Precision /@ Values[rv], Infinity]]]]];
  csE = Map[Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, #]] &, csA, {2}];
  Lc = numV[LcE]; rc = Map[numA, rcE, {2}]; cs = Map[numA, csA, {2}],
cs = {};
Do[With[{rhsk = Table[rc[[i, k - kmin + 1]] - Sum[Lc[[i, j + 1]] . cs[[k - j - kmin + 1]], {j, 1, k - kmin}], {i, sel}]},
   AppendTo[cs, Expand[L0i . rhsk]]], {k, kmin, K}];
stamp["solved orders ", kmin, " .. ", K, If[numSolve, " (numerically)", ""], "; rows used ", InputForm[allRows[[sel, 1]]]];
If[! numSolve, wordVals[{cs, rc[[okR]], Lc[[okR]]}]];]
csN = numV /@ cs;
res = Table[Max[Abs[Table[numV[rc[[i, k - kmin + 1]] - Sum[Lc[[i, j + 1]] . cs[[k - j - kmin + 1]], {j, 0, k - kmin}]], {i, okR}]]], {k, kmin, K}];
stamp["consistency of all ", Length[okR], " rows, per order (max |residual|): ", N[res, 3]];
(* x166y13 (2026-12-15, notes item 244(s)): forced rows outside okR (not exact through all orders) are compared with c at the orders
   through which they are exact (vN); they do not enter the solve. *)
If[forceL =!= {}, Do[If[MemberQ[forceL, allRows[[i, 1, 2 ;; 4]]],
    Print["   forced row ", InputForm[allRows[[i, 1]]], ": needed ", MemberQ[need, i], ", in okR ", MemberQ[okR, i], ", exact through eps^", kmin + vN[[i]], " (rOrd ", rOrd[[i]],
     "); residuals from eps^", kmin, " ", Quiet[N[Table[numV[rc[[i, k - kmin + 1]] - Sum[Lc[[i, j + 1]] . cs[[k - j - kmin + 1]], {j, 0, k - kmin}]], {k, kmin, Min[K, kmin + vN[[i]]]}], 4]],
     "; rhs ", Quiet[N[numV[rc[[i, 1 ;; Min[K, kmin + vN[[i]]] - kmin + 1]]], 5]]]], {i, nr}]];
(* x159 option cons=<n>: if rows are off, n greedy full-rank selections over shuffled row orders (numerical solve); the selection with the
   largest set of consistent rows (all orders < 1e-10) replaces sel, and c is re-solved exactly.  A wrong row is generically inconsistent,
   so the largest consistent set (many more rows than d) carries the boundary constants; its complement is printed. *)
With[{o = Select[args, StringStartsQ[#, "cons="] &]}, If[o =!= {} && Max[Abs[N[res]]] > 10^-10, Module[{ntr = ToExpression[StringDrop[o[[1]], 5]],
     LcN = If[assoc && FreeQ[LcE, G1 | IW | IWB], N[LcE, 600], numV[Lc]], rcN = numV[rc], best = {-1, sel, {}}, offOf},   (* x166y16: exact rows at 600 digits *)
    offOf[c2_] := Select[okR, Max[Abs[Table[rcN[[#, k - kmin + 1]] - Sum[LcN[[#, j + 1]] . c2[[k - j - kmin + 1]], {j, 0, k - kmin}], {k, kmin, K}]]] >= 10^-10 &];
    SeedRandom[1];
    Do[Module[{ord = If[t == 1, okR, RandomSample[okR]], s2 = {}, cs2 = {}, off},
       Do[If[Length[s2] < d && MatrixRank[L0[[Append[s2, i]]]] > Length[s2], AppendTo[s2, i]], {i, ord}];
       If[Length[s2] == d,
        With[{Li = Inverse[LcN[[s2, 1]]]}, Do[AppendTo[cs2, Li . Table[rcN[[i, k - kmin + 1]] - Sum[LcN[[i, j + 1]] . cs2[[k - j - kmin + 1]], {j, 1, k - kmin}], {i, s2}]], {k, kmin, K}]];
        off = offOf[cs2]; If[Length[okR] - Length[off] > best[[1]], best = {Length[okR] - Length[off], s2, off}]]], {t, ntr}];
    stamp["cons: best of ", ntr, " selections: ", best[[1]], " of ", Length[okR], " rows consistent; selection ", InputForm[allRows[[best[[2]], 1]]],
     "; off rows ", InputForm[allRows[[best[[3]], 1]]]];
    If[Sort[best[[2]]] =!= Sort[sel], sel = best[[2]]; L0i = If[numSolve, Inverse[Lc[[sel, 1]]], Inverse[L0[[sel]]]];
     If[assoc, csA = If[facQ, Block[{rcE = rcP}, solveA[sel]], solveA[sel]]; csE = Map[Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, #]] &, csA, {2}]; cs = Map[numA, csA, {2}],
      cs = {}; Do[With[{rhsk = Table[rc[[i, k - kmin + 1]] - Sum[Lc[[i, j + 1]] . cs[[k - j - kmin + 1]], {j, 1, k - kmin}], {i, sel}]},
        AppendTo[cs, Expand[L0i . rhsk]]], {k, kmin, K}]];
     csN = numV /@ cs;
     res = Table[Max[Abs[Table[numV[rc[[i, k - kmin + 1]] - Sum[Lc[[i, j + 1]] . cs[[k - j - kmin + 1]], {j, 0, k - kmin}]], {i, Complement[okR, best[[3]]]}]]], {k, kmin, K}];
     stamp["cons: re-solved exactly; consistency of the ", best[[1]], " consistent rows, per order: ", N[res, 3]]]]]];
(* x153 option loo: leave-one-out over the selected rows (numeric): a single wrong selected row makes every other row inconsistent;
   dropping it (and re-selecting a full-rank set from the rest) makes all residuals vanish *)
If[MemberQ[args, "loo"], Module[{LcN = numV[Lc], rcN = numV[rc], sel2, cs2, r2},
   Do[sel2 = {}; Do[If[i =!= drop && MatrixRank[L0[[Append[sel2, i]]]] > Length[sel2], AppendTo[sel2, i]], {i, okR}];
    If[Length[sel2] < d, Print["   loo: without row ", InputForm[allRows[[drop, 1]]], ": rank ", Length[sel2], " < d"]; Continue[]];
    cs2 = {}; With[{Li = Inverse[N[LcN[[sel2, 1]], 20]]},
     Do[AppendTo[cs2, Li . Table[rcN[[i, k - kmin + 1]] - Sum[LcN[[i, j + 1]] . cs2[[k - j - kmin + 1]], {j, 1, k - kmin}], {i, sel2}]], {k, kmin, K}]];
    r2 = Table[Max[Abs[Table[rcN[[i, k - kmin + 1]] - Sum[LcN[[i, j + 1]] . cs2[[k - j - kmin + 1]], {j, 0, k - kmin}], {i, Complement[okR, {drop}]}]]], {k, kmin, K}];
    Print["   loo: without row ", InputForm[allRows[[drop, 1]]], ": max residual per order ", N[r2, 3],
     "; rows still off (> 1e-8): ", InputForm[allRows[[Select[Complement[okR, {drop}], Max[Abs[Table[rcN[[#, k - kmin + 1]] - Sum[LcN[[#, j + 1]] . cs2[[k - j - kmin + 1]], {j, 0, k - kmin}], {k, kmin, K}]]] > 10^-8 &], 1]]]], {drop, sel}]]];
Do[With[{rr = Table[numV[rc[[i, k - kmin + 1]] - Sum[Lc[[i, j + 1]] . cs[[k - j - kmin + 1]], {j, 0, k - kmin}]], {k, kmin, K}]},
   If[Max[Abs[rr]] > 10^-12, Print["   row ", InputForm[allRows[[i, 1]]], " rOrd ", rOrd[[i]], " residuals ", N[rr, 4], "; rhs ", N[numV[rc[[i]]], 6], "; row.c ",
     N[numV[Table[Sum[Lc[[i, j + 1]] . cs[[k - j - kmin + 1]], {j, 0, k - kmin}], {k, kmin, K}]], 6]]]], {i, okR}];
If[MemberQ[args, "rowvec"], Do[Print["   rowvec ", InputForm[allRows[[i, 1]]], If[MemberQ[sel, i], " SEL", ""], " rOrd ", rOrd[[i]], " L ", InputForm[Lc[[i]]], " rhs ", InputForm[N[numV[rc[[i]]], 25]]], {i, okR}];
  Do[Print["   cvec eps^", kmin + k - 1, " ", InputForm[N[numV[cs[[k]]], 25]]], {k, Length[cs]}]];
If[MemberQ[args, "rowdump"], Do[With[{Li = Table[Total[Table[Lc[[i, j + 1, q]] eps^j, {j, 0, Length[Lc[[i]]] - 1}]], {q, d}],
      rr = Table[numV[rc[[i, k - kmin + 1]] - Sum[Lc[[i, j + 1]] . cs[[k - j - kmin + 1]], {j, 0, k - kmin}]], {k, kmin, K}]},
    Print["   rowdump ", InputForm[allRows[[i, 1]]], If[MemberQ[sel, i], " SEL", ""], " couples to ", Flatten[Position[Li, q_ /; q =!= 0, {1}, Heads -> False]],
     "; L.c1 coefficient ", InputForm[Factor[Normal[Series[Li[[1]], {eps, 0, 3}]]]], "; max residual ", N[Max[Abs[rr]], 3]]], {i, okR}]];
Do[Print["c at eps^", kmin + k - 1, ": ", InputForm[N[csN[[k]], 12]]], {k, Length[cs]}];
Put[<|"c" -> If[assoc, csE, cs], "kmin" -> kmin, "lams" -> lams, "Bl" -> Bl, "Jl" -> Jl, "JlE" -> If[gen, JlE, None], "Bal" -> If[gen, Bacc, None], "rows" -> allRows[[All, 1]], "sel" -> sel, "G1" -> g1v, "IW" -> iwv, "IWB" -> iwvB,
   "yb" -> yb, "yp" -> yp, "mono" -> If[Im[yb] == 0, "|y-yb|", "(y-yb) spv/|spv|"], "sub" -> sub, "S" -> S, "Masters" -> e["Masters"], "numsolve" -> numSolve|>, odir <> "Kfam/" <> fam <> If[gen, suf <> "_c166r.m",   (* x166g: own output name, the c110g files of earlier runs are kept *)
    If[twisted, "_sl_c110zf.m", "_sl_c110ze.m"]]];
stamp["done"];
