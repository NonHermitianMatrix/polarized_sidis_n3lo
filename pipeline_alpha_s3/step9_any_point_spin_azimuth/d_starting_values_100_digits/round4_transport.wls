(* round4_transport.wls: Solves the equation with these constants. *)
(* round4_transport (2026-12-26) = round2_exact_constants_insert_first with the option rhosuf=<s>: the exact row expressions are read from keyval/rho/<tag><s>.m
   (rhosuf=.j2x: double-soft rows exact in words, round4_two_soft_loops_constants.wls) and the row values are written to keyval/rho/<fam><suf><s>.rpg<rpg>.m;
   the comparison "against the existing file of row values" is still made with keyval/rho/<fam><suf>.rpg<rpg>.m.  Nothing else changed. *)
(* round2_exact_constants_insert_first = round2_exact_constants_looser_test with the exact constants substituted before the words (block "y124e").
   round2_exact_constants_looser_test = round2_exact_constants with the gate against the stored row values at 10^-10 (block "y124d").
   round2_exact_constants = y124b_transport with the word evaluator gEvalV for the row words (block "y124c") and a comparison with an
   existing file keyval/rho/<fam><suf>.rpg<rpg>.m before it is overwritten.
   y124b_transport = y124_transport with the exact constants of the rows numericized one by one (block "y124b").
   y124_transport (2026-12-25) = transport_gluon_channels_high_precision with option rho=<rpg>: row placeholders of c re-evaluated from keyval/rho (see the block "y124" below).
   usage as x200gch2: <fam> <suf> <ys> <nodes> <digits> <pg> from=<boundary file> tag=<tag> pgall rho=<rpg> [g264] *)
(* x200gch2 (2026-12-19, notes 245(i)) = x200gch with option pgall: every word of c with stored precision below pg is re-evaluated (x200h kept
   those above 30 digits; F15 words at 30.7 digits gave omega accuracy -1 at eps^0 with P = 3); prints the precision of c per order.
   transport_gluon_channels (2026-12-18, notes item 245) = transport_from_stored_class_matrices with option kfile=<file relative to the work directory>: the amplitude
   coefficients K are read from that file (same master list as Kfam/<fam>_sl.m, checked) instead of the production file.  With
   from=<transport file> and tag=<name> this gives omega of the gluon channels from the stored class matrices, no transport. *)
(* transport_from_stored_class_matrices (2026-12-18, notes item 244(ai)) = transport_quark_channels with (1) from=<file in Kfam>: the class matrices are read from the key
   "g" of an existing transport file instead of being transported; (2) per column q of each class the contribution to omega:
   key "omcol" of the result, {lam, q} -> <|"c" -> {{o, c_q at eps^o}}, "om" -> <|key -> {{o, coefficient}}|>|> for the keys
   {qq_UU | qqbar_UU, proj, {p, 0, 0, 0}}, so that omega_key = Sum_q om_q c_q.
   transport_quark_channels (2026-12-18, notes item 244(ah)) = transport_quark_channels_v1 with the unit solve protected against right-hand sides of
   precision 0 (inexact zeros next to non-zero entries made the LinearSolveFunction return exact zeros: F67 block {11,49,55,56,58,59}).
   transport_quark_channels_v1 (2026-12-16, notes item 244(x)) = x200t on a segmented contour, with the accuracy checked on omega.
   x200t (one Chebyshev interval on the whole contour) converges like rho^-N only with a constant max_ellipse/max_path; a singular
   point near the start of the path (F13: -0.0126, apparent, with poles of growing order in A_k) makes that constant large, and the
   256/192-node check per column passed while omega was wrong at O(1) (item 244(w)).  Here the same general solution is applied on
   sub-intervals [x_s, x_(s+1)] of the contour parameter: the breakpoints are chosen greedily so that every sub-interval has Bernstein
   parameter >= segrho (default 4) with respect to all preimages of the singular points, N_s = min(96, max(32, segdig/log10 rho_s)) nodes
   (segdig default 48).  On each sub-interval: collocation units G = (1 - Q A0)^-1 (G(x_s) + Q F), single components
   phi g = phi(x_s) g(x_s) + Int phi F; start values = end values of the previous sub-interval; the first starts at y = 0 with Bl.
   The transport runs at N_s and at 3/4 N_s, and omega (and the masters) are assembled from both: the printed difference is the
   accuracy of omega itself.  Options (after the six positional arguments; pass pg = 0): kap=<rational> (contour override, must be
   admissible), segrho=, segdig=, tag=<name> (output Kfam/<fam><suf>_tr200.m.<name>, default v; the production file is not touched).
   usage: transport_quark_channels_v1.wls <fam> <suf> "{1/3}" <nodes, ignored> <digits> 0 [kap=..] [segrho=..] [segdig=..] [tag=..] [g264] [noeq] *)
(* x200t_transport (2026-12-14, notes item 244(o)) = x200s with an atomic output: Put to <file>.tmp<pid>, delete the old file, rename.
   Some tr200 files rewritten in place kept the tail of the longer previous file (F45 and others unreadable by Get). *)
(* x200s_transport (2026-12-14, notes item 244(n)) = x200r with the contour chosen by the convergence rate.  Chebyshev collocation in x
   converges like rho^-N, rho = the smallest Bernstein-ellipse parameter of the preimages x(r) of the singular points r under the path
   y(x) = x + I kap x (ymax - x)/ymax (both preimages; rho(X) = max |X +- Sqrt[X^2 - 1]|, X = 2 x/ymax - 1).  kap in {0, 1/8, .., 2}
   maximizes min_r rho, subject to kap > 0 if a root lies on (0, ymax) and to no complex root between the path and the segment
   (Im r >= 2 kap Re r (ymax - Re r)/ymax for 0 < Re r < ymax); x200r's fixed kap = 2 approached the upper member of complex pairs near
   the segment (F40, F15, F11).  Nodes: nN = max(nN, min(256, 40/log10 rho)), so the 3/4-node check reaches ~10^-30 where possible. *)
(* x200r_transport (2026-12-14, notes item 244(n)) = x200q on a complex contour.  For every family and class the transport is the same
   object, g' = A g - g J/y with A = Sum_k eps^k A_k, entries Sum c (y - a)^-m over one shared alphabet (orders up to 8 at letters away
   from [0, 1/3]); its solution is the path-ordered exponential (Chen iterated integrals), which depends only on the homotopy class of the
   path.  All singular points on (0, 1/3) are apparent (x266, x268: residue eigenvalue 1 or poles of the frame components, F16, F18, F21,
   F37), and passing above them is the +i0 continuation in any case.  So the transport runs on y(x) = x + I kap x (ymax - x)/ymax,
   x in [0, ymax] on the same Chebyshev nodes: integrands times dy/dx, A, 1/y and the twist on the path, endpoint y = ymax unchanged.
   kap = 2, lowered so that no complex root of a denominator factor of A lies between the path and the segment (kap <= Im r ymax /
   (2 Re r (ymax - Re r)) for 0 < Re r < ymax).  No per-letter treatment.  Evaluation only at y_e = ymax. *)
(* x200q_transport (2026-12-14, notes item 244(l)) = x200p + cycles of the eps^0 coupling between units merged: the strongly connected
   components of the unit graph become collocation units (solved as one block, (1 - Q A0_bb) G_b = ...), so a frame gauge that couples a
   lower component to later ones at eps^0 (F37: kind-1 row gauge with pivot 15) can be transported. *)
(* x200p_transport (2026-12-14, notes item 244(j)) = x200n + option g264: the frame gauge of remove_apparent_singularities_gauge (Kfam/<fam>_sl_g264.m) that removes
   the confluent apparent points P(y, eps) = 0 (root ~ eps at s23 = 0; their eps expansion puts poles of order k+1 at y = 0 into A_k and the
   transport fails).  ht = B g: A -> A' (stored), Bl -> B(0)^-1 Bl; if that has eps^-pB, the data eps^pB B(0)^-1 Bl are transported through
   pB more orders and the result is divided by eps^pB (same exact orders); before the assembly ht = B(y_e) g. *)
(* x200n_transport (2026-12-14, notes item 244(h)) = x200m + exact diagonal equilibration of the frame.  F37: masters of one collocation
   block differ in normalisation by 10^57 (entries s_i/s_j of A0), and the order-by-order collocation returned garbage with full precision
   tags (LinearSolve does not propagate conditioning).  g = Dq gt, Dq = diag(10^xq), xq integers from the least-squares fit
   x_i - x_j = log10 |A_ij(ymax/2)| over the off-diagonal entries (max over the eps orders): A_k -> Dq^-1 A_k Dq, Bl -> Dq^-1 Bl, and ht -> Dq ht
   before the assembly, so the output is unchanged in exact arithmetic.  Option noeq: no equilibration.  The node-number differences are
   also printed relative to the largest value of the column. *)
(* x200m_transport = x200j with the row placeholders G1[{"RHO", ...}] (and {"ROWB", ...}) of the factored step 4 (x166z6+, option factor) kept
   at their stored values like the transport coefficients HJ: x200h re-evaluated every G1 key with stored precision < 30 as a GPL word, and
   for placeholders (exact row sums whose numbers have 25-30 digits after cancellations) that meant letters "RHO", "<fam>": wrong omega for
   F17, F18, F21, F24, F28, F42, F84 (2026-12-14). *)
(* x200j_transport (2026-12-14, notes item 242(af)) = x200i with $MaxExtraPrecision = 60 for the substitution into c.  c carries exact
   constant combinations that vanish identically but are not simplified (e.g. Log[49]/a - 2 Log[7]/a); meeting the 42-digit word values,
   each is numericized and, being zero, re-evaluated with extra precision up to $MaxExtraPrecision (4000 digits) - F12, F20: > 35 min at
   that line, F11 printed N::meprec there.  With 60 a vanishing combination is 0 with accuracy ~100, beyond the 42 digits of the words. *)
(* x200i_transport (2026-12-14, notes item 242(af)) = x200h with the word values substituted through Dispatch tables.  c /. (list of
   10^5 rules) scans every subexpression against the rules in sequence: F43 1650 s for 18041 words, F11 and F12 (92042, 117084 words)
   > 6 h at that line; the hashed table is one pass over c.  Same values, same output. *)
(* x200h_transport = x200g with the precision upgrade restricted to stored words below 30 digits (x200g re-evaluated all, changes 1e-37). *)
(* transport_exact_order (2026-12-14, notes item 242(u)) = x200f with the exact order of omega from the combined row: omega_key = w . ht,
   w = K_key . Dm exact in eps at y_e, ht exact through eps^(kmax + sh) (c known through kmax, G holomorphic), so omega_key is exact
   through kmax + sh - P_key, P_key = pole order of w (x227: P = max(pT, p), not pT + p).  Output also keeps the ht series ("ht") and P per key. *)
(* x200f_transport (2026-12-14, notes item 242(t)) = x200e with gEvalC (contour of gplNumHP; letters in (0,1) allowed).
   x200e_transport (2026-12-14, notes item 242(t)) = x200d with the words of c (option pg > 0) evaluated by gEval (Taylor transport) instead
   of the Runge-Kutta ODE gplNumHP, whose first segment needs ~10^6 stored steps at the regular singular point 0 (out of memory).
   x200d_transport (2026-12-14, notes item 239(f)) = x200c with the class matrix transported instead of the vector: per class lam the
   columns of G (G' = A G - G J/y, J = JlE = lam eps + N, N strictly upper triangular at eps^0, G(0) = Bl[lam]) are moved order by order
   (columns in increasing order: the eps^0 part of N couples a column to earlier ones at the same order), and ht(y_e) = Sum_lam
   G(y_e) y_e^J c_lam with y^J = y^(lam eps) Sum_p (N log y)^p/p!.  Covers Jordan classes; the transport does not depend on c.
   x200c_transport (2026-12-14, notes item 239) = x200b + the numerator basis: suffix _slnb reads the carried step-4 file of x202
   (Bl = eps^-sh W, keys "shift" and "kmaxc"): the transport runs in c orders, ht gets the factor eps^sh; the masters are mapped back,
   M_S(old basis) = A^-1 M'_S (Ainv of Kfam/<fam>_sl_nb.m), and omega uses the amplitude file and master list of _sl.
   x200b_transport (2026-12-14, notes item 238(e)) = x200_transport + blocks whose eps^0 part is more than the twist (flag blocks,
   period pieces): such a block b is solved as a unit at every order, G_b = g_b(0) + Q (A0_bb G_b + F_b) on the nodes, i.e. the linear
   system (1 - Q A0_bb) G_b = g_b(0) + Q F_b, factorized once per block and node number.  Twist components keep the integrating factor.
   The units (collocation blocks and single components) must be acyclic under the eps^0 coupling.
   x200_transport (2026-12-14, notes item 238): step 5, the transport of item 231(e) for a family with a general frame.
   Frame (x152e): f = T ht, ht' = M ht, masters M_S = diag(1/c_b0) f.  Step 4 (x166q): ht = Bal ht2 near s23 = 0 and, per class lam,
   ht2 = y^(lam eps) g_lam with g_lam holomorphic at 0, g_lam(0) = Bl[lam] c_lam (Bl, c, Bal, kmin from Kfam/<fam><suf>_c166q.m).
   g' = (A - lam eps/y) g,  A = Bal^-1 (M Bal - Bal'),  A = Sum_k eps^k A_k.  Order n:  g_n' = A_0 g_n + Sum_(k>=1) A_k g_(n-k) - (lam/y) g_(n-1).
   A_0 must be the twist on the diagonal (-1/2 dlog Rc or 0) plus an acyclic off-diagonal part; then each component, in topological
   order, is one integral:  g_i = (g_i(0) + Int_0^y phi_i F_i)/phi_i,  phi_i = (Rc_i(y)/Rc_i(0))^(1/2) (or 1),  F_i = the rest of row i.
   The 1/y terms of F_i cancel at y = 0 (holomorphy, R(eps) U0 c = lam eps U0 c); first-kind Chebyshev nodes avoid y = 0.
   Integration: Chebyshev series on [0, ymax], cumulative integral b_m = (a_(m-1) - a_(m+1))/(2m), run at two node numbers (check).
   Output Kfam/<fam><suf>_tr200.m: per evaluation point y_e, the masters f(y_e) of the subsystem and, per amplitude structure of
   Kfam/<fam><suf>.m, omega = Sum_m K_m Disc M_m as eps series through the order that is exact (c orders, eps poles of T and K).
   Word values: with a 6th argument pg > 0 the GPL words G1[w] of c are re-evaluated by gplNumC's contour ODE at precision goal pg
   (x166q stores them with PrecisionGoal 20); words G1[{"HJ", ..}] keep the stored numbers.
   usage: x200_transport.wls <fam> <suf> [ys = {1/3}] [nodes = 96] [digits = 60] [pg = 0] *)
$HistoryLength = 0; $MaxExtraPrecision = 4000; t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; suf = args[[2]];
ys = If[Length[args] >= 3, ToExpression[args[[3]]], {1/3}]; nN = If[Length[args] >= 4, ToExpression[args[[4]]], 96];
wp = If[Length[args] >= 5, ToExpression[args[[5]]], 60]; ymax = Max[ys]; pg = If[Length[args] >= 6, ToExpression[args[[6]]], 0];
optv[s_, d_] := With[{p = Select[args, StringStartsQ[#, s <> "="] &]}, If[p === {}, d, StringDrop[First[p], StringLength[s] + 1]]];   (* x200v *)
kapO = With[{v = optv["kap", None]}, If[v === None, None, ToExpression[v]]]; segRho = ToExpression[optv["segrho", "4"]]; segDig = ToExpression[optv["segdig", "48"]]; tag = optv["tag", "v"];
kf[x_] := odir <> "Kfam/" <> fam <> suf <> x;
gfr = Get[kf["_gframe.m"]]; If[gfr["pole0"] > 1, Print["frame not Fuchsian at s23 = 0"]; Exit[2]];
M = gfr["M"]; T = gfr["T"]; S = gfr["S"]; Rc = gfr["Rc"]; n = Length[M];
b0 = Get[kf["_b0.m"]]; cb = b0["c"][[S]]; dsc = Get[kf["_disc.m"]];
If[! FileExistsQ[kf["_c166q.m"]], Print["no step-4 file ", kf["_c166q.m"]]; Exit[3]];
cf = Get[kf["_c166q.m"]]; lams = cf["lams"]; Bl = cf["Bl"]; kmin = cf["kmin"]; Bal = cf["Bal"] /. y -> s23;
(* Jordan classes allowed (x200d) *)
g1hp = {};
(* x200e: the words are evaluated by the Taylor transport of multiple_polylog_library.m (gEval, copied unchanged): the triangular system
   (x - a1) G'(a1, w; x) = G(w; x) expanded at points spaced by half the distance to the nearest letter, plus the log series at 1.
   gplNumHP (x200d) integrated the same system by an explicit Runge-Kutta from s = 10^-(pg+12); at the regular singular point 0 the
   local error scales like (h/t)^9, so precision goal 40 forces h ~ 4 10^-5 t, ~3 10^6 steps in the first segment, all stored by
   NDSolveValue: the deep transports died at 64-128 GB inside that segment (notes item 242(t)).  The words of c have no trailing 0
   (regularized) and no letter in (0,1) (x226), which is what gEval requires. *)
gEval[targets_List, prec_] := Module[{wp = prec + 20, words, lets, A, has1, xend, vals, c, r, d, K, ser, g, h, a, rho, ym, Lm, fr, f, u, Jr, cw, val},
   words = SortBy[Union[Flatten[Table[Drop[w, k], {w, targets}, {k, 0, Length[w]}], 1]], Length];
   lets = Union[Flatten[words]];
   If[AnyTrue[lets, Im[N[#]] == 0 && 0 < N[#] < 1 &] || AnyTrue[words, # =!= {} && Last[#] === 0 &],
    Print["FAIL gEval: letter in (0,1) or trailing zero ", InputForm[lets]]; Abort[]];
   A = N[lets, wp]; has1 = MemberQ[lets, 1];
   rho = If[has1, Min[Abs[1 - #] & /@ N[DeleteCases[lets, 1], wp]], 0];
   xend = If[has1, 1 - rho/2, 1];
   vals = Association[# -> If[# === {}, N[1, wp], N[0, wp]] & /@ words]; c = N[0, wp];
   While[c < xend,
    r = Min[Abs[c - #] & /@ If[c == 0, DeleteCases[A, x_ /; x == 0], A]]; d = Min[r/2, xend - c]; K = Ceiling[wp Log[10]/Log[r/d]] + 5;
    ser = Association[{} -> Join[{N[1, wp]}, ConstantArray[0, K]]];
    Do[If[w =!= {}, a = First[w]; h = ser[Rest[w]]; g = ConstantArray[0, K + 1]; g[[1]] = vals[w];
       If[c == 0 && a === 0, Do[g[[k + 1]] = h[[k + 1]]/k, {k, 1, K}],          (* x G' = G_rest at the origin *)
        Do[g[[k + 2]] = (h[[k + 1]] - k g[[k + 1]])/((k + 1) (c - a)), {k, 0, K - 1}]];
       ser[w] = g; vals[w] = g . (d^Range[0, K])], {w, words}];
    c = If[d == xend - c, xend, c + d]];
   If[! has1, Return[vals[#] & /@ targets]];
   K = Ceiling[wp Log[10]/Log[2]] + 5; ym = xend - 1; Lm = Log[1 - xend];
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
(* x200f: gEvalC = gEval with the expansion points on the contour of gplNumHP / x166q's gplNumC, t(s) = s + I kap s (1 - s),
   kap = min(1/4, half the smallest |Im| of the complex letters with 0 < Re < 1): the path passes above the real letters in (0,1)
   (F22, F26, F29, F88: 45/49, 1/5, 5/7, 1/4), as the stored values do.  Each step t(s) -> t(s') has |t(s') - t(s)| <= q (s' - s) <= r/2
   (q = Sqrt[1 + kap^2], r = distance to the nearest letter), so the expansion converges at the next point; the log series at 1 is
   matched at |1 - t| <= rho/2.  Without letters in (0,1) the contour and the segment [0, 1] are homotopic: same values as gEval. *)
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
If[pg > 0, Get[odir <> "eps_expansion_one_fold_endpoints.m"]; Get[odir <> "eps_expansion_two_fold.m"];
  Module[{g1s = Union[Cases[cf["c"], G1[_], Infinity]], hjs, reg, vals},
   hjs = Select[g1s, ! FreeQ[#, "HJ" | "RHO" | "ROWB"] &]; g1s = Complement[g1s, hjs];   (* x200m: row placeholders of the factored step 4 are not words *)
   nAll = Length[g1s]; g1s = Select[g1s, Precision[# /. cf["G1"]] < If[MemberQ[args, "pgall"], pg, 30] &];   (* x200gch2: option pgall *)   (* x200h: stored step-4 values with >= 30 digits are kept *)
   Print["x200h: words with stored precision < 30 (re-evaluated): ", Length[g1s], " of ", nAll];
   reg = Association[Table[g -> gclean[regG[g[[1]]]], {g, g1s}]];
   vals = With[{need = DeleteCases[Union[Flatten[Keys /@ Values[reg], 1]], {}]}, Association[Thread[need -> gEvalC[need, pg]]]];
   g1hp = Normal[Association[Table[g -> Chop[Total[KeyValueMap[#2 If[#1 === {}, 1, vals[#1]] &, reg[g]]], 10^-(pg - 5)], {g, g1s}]]];
   stamp["words re-evaluated at precision goal ", pg, ": ", Length[g1s], " (", Length[hjs], " transport coefficients and row placeholders kept); max change against the stored values ",
    ScientificForm[Max[Append[Abs[N[(g1s /. g1hp) - (g1s /. cf["G1"]), 30]], 0]], 3]]]];
(* y124c: gEvalV = gEvalC with (1) the Taylor recurrences run on all words of one length at once (lists over the words; the loop is over
   the order only), (2) the contour parameter kap = 1 when every letter is real: any path in the upper half plane is homotopic to the one
   of gEvalC (kap = 1/4), and the expansion points stay 4 times farther from the real letters in (0,1), so fewer points are needed,
   (3) the log series at 1 with the order loop as list operations.  Same recurrences:
     (c - a + y) G'(y) = H(y):  g_(k+1) = (h_k - k g_k)/((k + 1)(c - a));  at c = 0 with a = 0:  g_k = h_k/k. *)
gEvalV[targets_List, prec_] := Module[{wp = prec + 20, words, lets, A, has1, kap, q, tP, rho, send, c, sc, sn, r, dd, d, K, levels, nLev, restPos, firstNum, zeroPos,
    nzPos, lvVals, Gprev, G, ca, inv, pw, vals, xend, ym, Lm, fr, cw, a, Jr, rr, uu, u, f, val, unitV, zeroV, nw, hk, kr, ypw, lenNow},
   words = SortBy[Union[Flatten[Table[Drop[w, k], {w, targets}, {k, 0, Length[w]}], 1]], Length];
   lets = Union[Flatten[words]];
   If[AnyTrue[words, # =!= {} && Last[#] === 0 &], Print["FAIL gEvalV: trailing zero ", InputForm[lets]]; Abort[]];
   A = N[lets, wp]; has1 = MemberQ[lets, 1];
   kap = If[AllTrue[lets, Im[#] == 0 &], 1, Min[1/4, Min[Append[Abs[Im[Select[A, 0 < Re[#] < 1 && Im[#] != 0 &]]]/2, 1]]]]; q = Sqrt[1 + kap^2];
   tP[x_] := x + I kap x (1 - x);
   rho = If[has1, Min[Abs[1 - #] & /@ N[DeleteCases[lets, 1], wp]], 0];
   send = If[has1, 1 - rho/(2 q), N[1, wp]];
   levels = GatherBy[DeleteCases[words, {}], Length]; nLev = Length[levels];
   If[(Length[First[#]] & /@ levels) =!= Range[nLev], Print["FAIL gEvalV: word lengths ", Length[First[#]] & /@ levels]; Abort[]];
   restPos = Table[If[lv == 1, {}, With[{pos = AssociationThread[levels[[lv - 1]] -> Range[Length[levels[[lv - 1]]]]]}, Lookup[pos, Rest /@ levels[[lv]]]]], {lv, nLev}];
   If[! FreeQ[restPos, _Missing], Print["FAIL gEvalV: word set not closed under dropping the first letter"]; Abort[]];
   firstNum = Table[N[First /@ levels[[lv]], wp], {lv, nLev}];
   zeroPos = Table[Flatten[Position[First /@ levels[[lv]], 0, {1}, Heads -> False]], {lv, nLev}];
   nzPos = Table[Complement[Range[Length[levels[[lv]]]], zeroPos[[lv]]], {lv, nLev}];
   lvVals = Table[ConstantArray[N[0, wp], Length[levels[[lv]]]], {lv, nLev}];
   c = N[0, wp]; sc = N[0, wp];
   While[sc < send,
    r = Min[Abs[c - #] & /@ If[sc == 0, DeleteCases[A, x_ /; x == 0], A]]; sn = Min[sc + r/(2 q), send]; dd = tP[sn] - c; d = Abs[dd];
    K = Ceiling[wp Log[10]/Log[r/d]] + 5; pw = dd^Range[0, K]; Gprev = {};
    Do[nw = Length[levels[[lv]]]; unitV = ConstantArray[N[1, wp], nw]; zeroV = ConstantArray[N[0, wp], nw];
     G = ConstantArray[0, K + 1]; G[[1]] = lvVals[[lv]]; ca = c - firstNum[[lv]];
     If[sc == 0,
      inv = zeroV; If[nzPos[[lv]] =!= {}, inv[[nzPos[[lv]]]] = 1/ca[[nzPos[[lv]]]]];
      Do[hk = If[lv == 1, If[kk == 0, unitV, zeroV], Gprev[[kk + 1, restPos[[lv]]]]];
       G[[kk + 2]] = (hk - kk G[[kk + 1]]) inv/(kk + 1), {kk, 0, K - 1}];
      If[zeroPos[[lv]] =!= {},
       Do[G[[kk + 1, zeroPos[[lv]]]] = If[lv == 1, ConstantArray[N[0, wp], Length[zeroPos[[lv]]]], Gprev[[kk + 1, restPos[[lv]][[zeroPos[[lv]]]]]]]/kk, {kk, 1, K}]],
      inv = 1/ca;
      Do[hk = If[lv == 1, If[kk == 0, unitV, zeroV], Gprev[[kk + 1, restPos[[lv]]]]];
       G[[kk + 2]] = (hk - kk G[[kk + 1]]) inv/(kk + 1), {kk, 0, K - 1}]];
     lvVals[[lv]] = pw . G; Gprev = G, {lv, nLev}];
    sc = sn; c = tP[sc]];
   vals = Association[Join[{{} -> N[1, wp]}, Flatten[Table[Thread[levels[[lv]] -> lvVals[[lv]]], {lv, nLev}], 1]]];
   Gprev = {}; G = {};
   If[! has1, Return[vals[#] & /@ targets]];
   xend = c; K = Ceiling[wp Log[10]/Log[2]] + 5; ym = xend - 1; Lm = Log[1 - xend]; kr = Range[K]; ypw = ym^Range[0, K];
   fr = Association[{} -> {Join[{N[1, wp]}, ConstantArray[0, K]]}]; cw = Association[{} -> 1];
   lenNow = 0;
   Do[If[w =!= {}, If[Length[w] > lenNow, lenNow = Length[w]; fr = KeySelect[fr, Length[#] >= lenNow - 1 &]];   (* series two lengths back are not needed *)
      a = First[w]; rr = fr[Rest[w]]; Jr = Length[rr] - 1;
      If[a =!= 1,
       uu = ConstantArray[0, {K + 1, Jr + 1}];
       With[{rT = Transpose[rr], ia = 1/(1 - a)}, Do[uu[[kk + 1]] = (rT[[kk]] - uu[[kk]]) ia, {kk, 1, K}]];
       u = Transpose[uu];
       f = ConstantArray[0, {Jr + 2, K + 1}];
       Do[f[[jj + 1, 2 ;; K + 1]] = (u[[jj + 1, 2 ;; K + 1]] - (jj + 1) f[[jj + 2, 2 ;; K + 1]])/kr, {jj, Jr, 0, -1}];
       f = Most[f],
       f = ConstantArray[0, {Jr + 3, K + 1}];
       Do[f[[jj + 2, 1]] = rr[[jj + 1, 1]]/(jj + 1), {jj, 0, Jr}];
       Do[f[[jj + 1, 2 ;; K + 1]] = (If[jj <= Jr, rr[[jj + 1, 2 ;; K + 1]], ConstantArray[0, K]] - (jj + 1) f[[jj + 2, 2 ;; K + 1]])/kr, {jj, Jr + 1, 0, -1}];
       f = Most[f]];
      val = Sum[Lm^jj (f[[jj + 1]] . ypw), {jj, 0, Length[f] - 1}];
      f[[1, 1]] = vals[w] - val; cw[w] = f[[1, 1]]; fr[w] = f], {w, words}];
   cw[#] & /@ targets];
(* y124 (2026-12-25): option rho=<rpg>.  The row placeholders G1[{"RHO", tag, i, o}] of c are re-evaluated from their exact expressions
   keyval/rho/<tag>.m (x166z6: sums of words with exact coefficients, and transport coefficients HJ) with the words at rpg digits and
   the HJ of the step-4 file (series values of x257e).  The stored row values are 40-digit sums of 30-digit words and keep as few as
   4 digits after the cancellation; they were the limit of the boundary constants in 32 families.  Words are evaluated in groups of
   equal last letter (closed under dropping front letters), which bounds the memory.  Gate: new against stored value within the
   accuracy of the stored one.  The values are also written to keyval/rho/<fam><suf>.rpg<rpg>.m. *)
rpg = ToExpression[optv["rho", "0"]];
rhoSuf = optv["rhosuf", ""];   (* y147: row expressions keyval/rho/<tag><rhosuf>.m; values written to keyval/rho/<fam><suf><rhosuf>.rpg<rpg>.m *)
If[rpg > 0, If[! (pg > 0), Get[odir <> "eps_expansion_one_fold_endpoints.m"]; Get[odir <> "eps_expansion_two_fold.m"]];
  Module[{rowKeys, rowTags, rhoX, baseKeys, rhoE, rhoWords, rhoHJ, reg, need, groups, vals, wordRule, hjRule, rhoNew, rhoOld, dev, bad, nGrp = 0, constAtoms, constRule},
   rowKeys = Union[Cases[cf["c"], G1[{"RHO" | "ROWB", ___}], Infinity]];
   If[Cases[rowKeys, G1[{"ROWB", ___}]] =!= {}, Print["STOP y124: ROWB keys in c are not handled"]; Exit[5]];
   If[rowKeys =!= {},
    rowTags = Union[Cases[rowKeys, G1[{"RHO", tg_String, ___}] :> tg]];
    rhoX = Join @@ Table[If[! FileExistsQ[odir <> "keyval/rho/" <> tg <> rhoSuf <> ".m"], Print["STOP y124: no file keyval/rho/", tg, rhoSuf, ".m"]; Exit[5]];
       Print["y147: row expressions from keyval/rho/", tg, rhoSuf, ".m"]; Get[odir <> "keyval/rho/" <> tg <> rhoSuf <> ".m"], {tg, rowTags}];
    If[! SubsetQ[Keys[rhoX], rowKeys], Print["STOP y124: row keys without an exact expression: ", Length[Complement[rowKeys, Keys[rhoX]]]]; Exit[5]];
    baseKeys = Select[Keys[rhoX], MatchQ[#, G1[{"RHO", _, "b", __}]] &];
    rhoE = With[{br = Dispatch[Normal[KeyTake[rhoX, baseKeys]]]}, Association[Table[key -> (rhoX[key] /. br), {key, rowKeys}]]];
    If[! FreeQ[Values[rhoE], G1[{"RHO" | "ROWB", ___}]], Print["STOP y124: unresolved row keys inside the row expressions"]; Exit[5]];
    rhoWords = Union[Cases[Values[rhoE], G1[kk_List /; FreeQ[kk, _String]], Infinity]];
    rhoHJ = Union[Cases[Values[rhoE], G1[kk_List /; ! FreeQ[kk, _String]], Infinity]];
    If[! SubsetQ[Keys[cf["G1"]], rhoHJ], Print["STOP y124: transport coefficients of the rows missing in the step-4 table: ", Length[Complement[rhoHJ, Keys[cf["G1"]]]]]; Exit[5]];
    stamp["y124: ", Length[rowKeys], " row placeholders in c (tags ", rowTags, ", ", Length[baseKeys], " base keys); ", Length[rhoWords], " words, ", Length[rhoHJ],
     " transport coefficients (lowest accuracy ", N[Min[Append[Accuracy /@ (rhoHJ /. Normal[cf["G1"]]), Infinity]], 4], ")"];
    reg = Association[Table[wKey -> gclean[regG[wKey[[1]]]], {wKey, rhoWords}]];
    need = DeleteCases[Union[Flatten[Keys /@ Values[reg], 1]], {}];
    groups = GatherBy[need, Last];
    vals = Association[Table[nGrp++; With[{v = gEvalV[grpW, rpg]}, If[Mod[nGrp, 5] == 0, stamp["y124: word group ", nGrp, " of ", Length[groups]]]; Thread[grpW -> v]], {grpW, groups}]];
    stamp["y124: ", Length[need], " regularized words at ", rpg, " digits in ", Length[groups], " groups"];
    wordRule = Dispatch[Table[wKey -> Total[KeyValueMap[#2 If[#1 === {}, 1, vals[#1]] &, reg[wKey]]], {wKey, rhoWords}]];
    hjRule = Dispatch[Normal[KeyTake[cf["G1"], rhoHJ]]];
    (* y124b: the exact constants (PolyGamma, Log, PolyLog, Zeta, roots, Pi, EulerGamma) get their numbers one by one before the sums are
       formed; N on a whole row would meet coefficients that vanish identically (N::meprec, and time at 4000 digits). *)
    constAtoms = Select[Union[Cases[Values[rhoE] /. _G1 -> 0, (PolyGamma | Log | PolyLog | Zeta)[__] | Power[_, _Rational] | Pi | EulerGamma, Infinity]], NumericQ];
    constRule = Dispatch[Thread[constAtoms -> N[constAtoms, rpg + 30]]];
    stamp["y124b: ", Length[constAtoms], " exact constants as numbers at ", rpg + 30, " digits; heads ", Union[Head /@ constAtoms]];
    (* y124e: the constants first.  With the words first, an exact coefficient that vanishes identically (F19: 6 Log[9] - 12 Log[49] +
       6 Log[2401/9]) meets a number in a product and is numericized as a whole: N::meprec (value 0, correct, but a message). *)
    rhoNew = Association[Table[key -> (((rhoE[key] /. constRule) /. wordRule) /. hjRule), {key, rowKeys}]];
    rhoNew = Map[If[NumberQ[#] && Precision[#] === Infinity, N[#, rpg], #] &, rhoNew];
    If[! AllTrue[Values[rhoNew], NumberQ], Print["STOP y124: row values that are not numbers: ", Count[Values[rhoNew], _?(! NumberQ[#] &)]]; Exit[5]];
    rhoOld = Association[Table[key -> (key /. Normal[cf["G1"]]), {key, rowKeys}]];
    dev = Table[With[{o = rhoOld[key], nw = rhoNew[key]}, If[! NumberQ[o], {key, -1, 0}, {key, N[Abs[nw - o], 10], If[o == 0, 10^-25, N[10^(2 - Accuracy[o]), 10]]}]], {key, rowKeys}];
    bad = Select[dev, ! TrueQ[#[[2]] <= #[[3]]] &];
    stamp["y124: row values re-evaluated: ", Length[rhoNew], "; lowest precision new ", N[Min[Precision /@ Select[Values[rhoNew], # != 0 &]], 5], ", stored ",
     N[Min[Precision /@ Select[Values[rhoOld], NumberQ[#] && # != 0 &]], 5], "; largest |new - stored| ", ScientificForm[Max[Append[Select[dev[[All, 2]], # >= 0 &], 0]], 3],
     "; outside the stored accuracy: ", Length[bad]];
    (* y124d: the stored row values are less accurate than their tags (their words were; F42 row (2,1): stored off by 3.7 10^-27 - 1.8 10^-26 I
       against a 70-digit evaluation, tag 10^-30.7), so "outside the stored accuracy" is information; the gate is agreement at 10^-10. *)
    bad = Select[dev, ! TrueQ[#[[2]] <= 10^-10 Max[1, Abs[rhoOld[#[[1]]] /. x_ /; ! NumberQ[x] -> 1]]] &];
    If[bad =!= {}, Print["STOP y124d: new and stored row values differ by more than 10^-10, first cases {key, |diff|, stored tolerance}: ", InputForm[Take[bad, UpTo[5]]]]; Exit[6]];
    With[{pf = odir <> "keyval/rho/" <> fam <> suf <> ".rpg" <> ToString[rpg] <> ".m"},
     If[FileExistsQ[pf], Module[{prev = Get[pf], common},
        common = Intersection[Keys[prev], Keys[rhoNew]];
        stamp["y124c: against the existing file of row values (", Length[common], " common keys): largest |new - previous|/max(1, |previous|) ",
         ScientificForm[Max[Append[Table[N[Abs[rhoNew[key] - prev[key]]/Max[1, Abs[prev[key]]], 10], {key, common}], 0]], 3]]]]];
    Put[rhoNew, odir <> "keyval/rho/" <> fam <> suf <> rhoSuf <> ".rpg" <> ToString[rpg] <> ".m"];
    g1hp = Join[g1hp, Normal[rhoNew]]]]];
cvals = Block[{$MaxExtraPrecision = 60}, cf["c"] /. Dispatch[g1hp] /. Dispatch[Normal[cf["G1"]]] /. Dispatch[Normal[cf["IW"]]] /. Dispatch[Normal[cf["IWB"]]]];   (* x200j *)   (* x200i: hashed rules *) If[KeyExistsQ[cf, "kmaxc"], cvals = Take[cvals, cf["kmaxc"] - kmin + 1]];
Print["x200gch2: lowest precision of the non-zero constants per order ", Table[N[Min[Append[Precision /@ Select[Flatten[{cvals[[o]]}], # =!= 0 &], Infinity]], 4], {o, Length[cvals]}], "; row placeholders and transport coefficients in c ", Length[Union[Cases[cf["c"], G1[x_] /; ! FreeQ[x, "HJ" | "RHO" | "ROWB"], Infinity]]], ", their lowest stored precision ", N[Min[Append[Precision /@ (Union[Cases[cf["c"], G1[x_] /; ! FreeQ[x, "HJ" | "RHO" | "ROWB"], Infinity]] /. cf["G1"]), Infinity]], 4]];
nO = Length[cvals]; kmax = kmin + nO - 1; sh = Lookup[cf, "shift", 0];
nbq = suf === "_slnb"; sufK = If[nbq, "_sl", suf]; If[nbq, Ainv = Get[odir <> "Kfam/" <> fam <> "_sl_nb.m"]["Ainv"]];
dl = Length[First[Bl[#]]] & /@ lams; off = Association[Thread[lams -> Most[Prepend[Accumulate[dl], 0]]]];
stamp[fam, suf, ": ", n, " masters; classes ", Thread[lams -> dl], "; c at eps^", kmin, " .. eps^", kmax, "; balance at 0: ", Bal =!= IdentityMatrix[n]];
A = If[Bal === IdentityMatrix[n], M, Together[Inverse[Bal] . (M . Bal - D[Bal, s23])]];
gq264 = MemberQ[args, "g264"]; pB = 0;
If[gq264, Module[{g2 = Get[kf["_g264.m"]], ld},
   ld[x_] := If[x === 0, Infinity, With[{t = Together[x]}, If[t === 0, Infinity, Exponent[Expand[Numerator[t]], eps, Min] - Exponent[Expand[Denominator[t]], eps, Min]]]];
   A = g2["A"]; Bg = g2["B"];
   Bl = Association[Table[lam -> Together[g2["Binv0"] . Bl[lam]], {lam, lams}]];
   pB = Max[0, -Min[ld /@ Flatten[Values[Bl]]]];
   Bl = Association[Table[lam -> Together[eps^pB Bl[lam]], {lam, lams}]];
   stamp["x200p gauge of x264 (", Length[g2["log"]], " steps): data multiplied by eps^", pB]]];
(* eps expansion of A, orders 0 .. nO *)
nz = Select[Flatten[Table[{i, j}, {i, n}, {j, n}], 1], A[[#[[1]], #[[2]]]] =!= 0 &];
serE[e_] := Module[{sr = Series[e, {eps, 0, nO + pB}]}, If[Head[sr] =!= SeriesData, {Together[e]},
    If[sr[[4]] < 0, Print["negative eps power in the frame matrix"]; Exit[2]];
    Table[Together[SeriesCoefficient[sr, k]], {k, 0, nO + pB}]]];
Aser = Association[(# -> PadRight[serE[A[[#[[1]], #[[2]]]]], nO + pB + 1]) & /@ nz];
stamp["frame matrix expanded in eps: ", Length[nz], " non-zero entries"];
If[ys =!= {ymax}, Print["x200r: the contour ends at ymax; evaluation points other than ymax not implemented"]; Exit[2]];
Module[{dens, fac, rts, onS, cxOK, pre, rhoX, rhoK, cand, pathY, dist},
  dens = Union[Flatten[Map[Denominator, Values[Aser], {2}]]];
  fac = Union[Flatten[Table[Select[FactorList[d][[All, 1]], ! FreeQ[#, s23] &], {d, dens}]]];
  rts = Select[Flatten[Table[{f, #} & /@ (s23 /. NSolve[f == 0, s23, WorkingPrecision -> 30]), {f, fac}], 1], Abs[#[[2]]] > 10^-20 &];
  onS = Select[rts, Abs[Im[#[[2]]]] <= 10^-20 && 0 < Re[#[[2]]] < ymax &];
  cxOK[k_] := AllTrue[rts, ! (0 < Re[#[[2]]] < ymax && 10^-20 < Im[#[[2]]] < 2 k Re[#[[2]]] (ymax - Re[#[[2]]])/ymax) &];
  pre[k_, r_] := If[k == 0, {r}, x /. NSolve[x + I k x (ymax - x)/ymax == r, x, WorkingPrecision -> 30]];
  rhoX[X_] := Max[Abs[X + Sqrt[X^2 - 1]], Abs[X - Sqrt[X^2 - 1]]];
  rhoK[k_] := Min[Flatten[Table[rhoX[2 #/ymax - 1] & /@ pre[k, r[[2]]], {r, rts}]]];
  cand = Select[Range[0, 2, 1/8], (# > 0 || onS === {}) && cxOK[#] &];
  If[cand === {}, Print["x200s: no admissible contour"]; Exit[3]];
  cand = {#, rhoK[#]} & /@ cand; {kap, rhoS} = First[MaximalBy[cand, Last]];
  If[kapO =!= None, If[! cxOK[kapO] || (kapO == 0 && onS =!= {}), Print["x200v: kap override ", kapO, " not admissible"]; Exit[3]]; kap = kapO; rhoS = rhoK[kap]];   (* x200v *)
  If[rhoS <= 1 + 10^-6, Print["x200s: singular point at an endpoint of the contour"]; Exit[3]];
  segs = Module[{pz = N[Flatten[Table[pre[kap, r[[2]]], {r, rts}]], 30], rS, a = 0, b, lo, hi, out = {}},   (* x200v: sub-intervals *)
    rS[x1_, x2_] := Min[rhoX[(2 # - x1 - x2)/(x2 - x1)] & /@ pz];
    While[a < ymax,
     If[rS[a, ymax] >= segRho, b = ymax,
      lo = a; hi = ymax; Do[With[{m = (lo + hi)/2}, If[rS[a, m] >= segRho, lo = m, hi = m]], {50}];
      b = Rationalize[N[lo, 30], 10^-12]; If[b <= a, Print["x200v: no sub-interval with rho >= ", segRho, " after x = ", N[a]]; Exit[3]]];
     AppendTo[out, {a, b, Min[96, Max[32, Ceiling[segDig/Log10[rS[a, b]]]]], N[rS[a, b], 4]}]; a = b;
     If[Length[out] > 60, Print["x200v: more than 60 sub-intervals"]; Exit[3]]];
    out];
  pathY = Table[x + I kap x (ymax - x)/ymax, {x, N[Range[0, 400] ymax/400]}];
  dist = SortBy[Table[{InputForm[r[[1]]], N[r[[2]], 5], N[Min[Abs[pathY - r[[2]]]], 3]}, {r, rts}], Last];
  stamp["x200v contour: kap = ", kap, ", one-interval rho = ", N[rhoS, 4], "; ", Length[segs], " sub-intervals {x_s, x_(s+1), nodes, rho}: ", N[segs, 4], "; real roots on (0, ymax), passed above: ",
   {InputForm[#[[1]]], N[Re[#[[2]]], 5]} & /@ onS, "; closest roots to the path {factor, root, distance}: ", Take[dist, UpTo[6]]]];
xq = ConstantArray[0, n];
If[! MemberQ[args, "noeq"], Module[{prs, Lv, ok, Mx, rhs, after},
   prs = Select[Keys[Aser], #[[1]] =!= #[[2]] &];
   Lv = Table[With[{v = Max[Abs[N[Aser[p] /. s23 -> ymax/2, 30]]]}, If[v > 0, Log10[v], None]], {p, prs}];
   ok = Flatten[Position[Lv, _?NumericQ, {1}, Heads -> False]];
   Mx = SparseArray[Join[Flatten[Table[{{k, prs[[ok[[k]], 1]]} -> 1., {k, prs[[ok[[k]], 2]]} -> -1.}, {k, Length[ok]}], 1],
       Table[{Length[ok] + i, i} -> 0.001, {i, n}]], {Length[ok] + n, n}];
   rhs = Join[N[Lv[[ok]]], ConstantArray[0., n]];
   xq = Round[LeastSquares[Mx, rhs]];
   after = Table[Lv[[k]] - xq[[prs[[k, 1]]]] + xq[[prs[[k, 2]]]], {k, ok}];
   Aser = Association[KeyValueMap[#1 -> #2 10^(xq[[#1[[2]]]] - xq[[#1[[1]]]]) &, Aser]];
   Bl = Association[Table[lam -> (10^-xq) Bl[lam], {lam, lams}]];
   stamp["x200n equilibration: exponents xq in ", MinMax[xq], "; largest |log10 entry| of the off-diagonal frame before ", Round[Max[Abs[N[Lv[[ok]]]]], 0.1],
    ", after ", Round[Max[Abs[after]], 0.1]]]];
(* eps^0 part: twist on the diagonal, acyclic off-diagonal *)
chi = Table[If[Rc[[i]] === 1, 0, 1], {i, n}];
okD = Table[Together[Lookup[Aser, Key[{i, i}], {0}][[1]] + chi[[i]] D[Rc[[i]], s23]/(2 Rc[[i]])] === 0, {i, n}];
e0 = Select[nz, #[[1]] =!= #[[2]] && Aser[#][[1]] =!= 0 &];
blocksF = gfr["blocks"]; If[Sort[Flatten[blocksF]] =!= Range[n], Print["frame blocks do not partition the masters"]; Exit[2]];
collB = Select[blocksF, Function[b, ! AllTrue[b, okD[[#]] &] ||
     ! AcyclicGraphQ[Graph[b, DirectedEdge[#[[2]], #[[1]]] & /@ Select[e0, MemberQ[b, #[[1]]] && MemberQ[b, #[[2]]] &]]]]];
units = collB; unitOf = ConstantArray[0, n]; Do[unitOf[[units[[u]]]] = u, {u, Length[units]}];
Do[If[unitOf[[i]] == 0, AppendTo[units, {i}]; unitOf[[i]] = Length[units]], {i, n}];
isColl[u_] := u <= Length[collB];
ug = Graph[Range[Length[units]], Union[DirectedEdge[unitOf[[#[[2]]]], unitOf[[#[[1]]]]] & /@ Select[e0, unitOf[[#[[1]]]] != unitOf[[#[[2]]]] &]]];
If[! AcyclicGraphQ[ug], Module[{sc = Select[ConnectedComponents[ug], Length[#] > 1 &], mset, keepC, keepS},
   mset = Flatten[sc];
   keepC = Select[Range[Length[collB]], ! MemberQ[mset, #] &];
   keepS = Select[Range[Length[collB] + 1, Length[units]], ! MemberQ[mset, #] &];
   collB = Join[units[[keepC]], Table[Sort[Flatten[units[[c]]]], {c, sc}]];
   units = Join[collB, units[[keepS]]];
   unitOf = ConstantArray[0, n]; Do[unitOf[[units[[u]]]] = u, {u, Length[units]}];
   ug = Graph[Range[Length[units]], Union[DirectedEdge[unitOf[[#[[2]]]], unitOf[[#[[1]]]]] & /@ Select[e0, unitOf[[#[[1]]]] != unitOf[[#[[2]]]] &]]];
   stamp["x200q: eps^0 cycles between units merged into ", Length[sc], " collocation units of sizes ", Length /@ Take[collB, -Length[sc]]]]];
If[! AcyclicGraphQ[ug], Print["eps^0 coupling between units is cyclic: not implemented here"]; Exit[3]];
uord = TopologicalSort[ug];
stamp["eps^0 part: ", Length[collB], " blocks solved as units (sizes ", Length /@ collB, "), twist on ", Total[chi[[Flatten[units[[Length[collB] + 1 ;;]]]]]],
  " single components, ", Length[e0], " couplings"];
If[AnyTrue[Select[Flatten[units[[Length[collB] + 1 ;;]]], chi[[#]] == 1 &], Function[i, (Rc[[i]] /. s23 -> 0) == 0 ||
      Select[Cases[NSolve[Rc[[i]] == 0, s23, Reals], (s23 -> v_) :> v], 0 < # <= ymax &] =!= {}]],
  Print["a radicand vanishes at 0 or changes sign on [0, ymax]: not implemented here"]; Exit[3]];
(* x200v: Chebyshev machinery on a sub-interval [xa, xb] of the contour parameter, first-kind nodes *)
cheb[nn_, xa_, xb_] := Module[{th = N[Pi (2 Range[nn] - 1)/(2 nn), wp], x, Cm, Q},
   x = Cos[th]; Cm = N[2/nn, wp] Table[Cos[m th], {m, 0, nn - 1}];
   (* cumulative integral from xa: node values -> coefficients b_0..b_nn -> values at nodes *)
   Q = Module[{a = Cm, bm, b0r}, bm = Table[(If[m - 1 >= 0, a[[m]], 0] - If[m + 1 <= nn - 1, a[[m + 2]], 0])/(2 m), {m, 1, nn}];
     b0r = -2 Sum[(-1)^m bm[[m]], {m, 1, nn}];
     (Outer[Times, ConstantArray[1, nn], b0r/2] + Sum[Outer[Times, Cos[m th], bm[[m]]], {m, 1, nn}]) (xb - xa)/2];
   <|"y" -> xa + (xb - xa) (1 + x)/2, "Q" -> Q, "ev1" -> (Join[{1/2}, ConstantArray[1, nn - 1]] . Cm)|>];
(* one transport, nodes fac N_s per sub-interval: per class lam the values g_n(ymax) *)
transport[fac_] := Module[{endv = <||>, res0L = <||>},
   Do[Module[{xa = sg[[1]], xb = sg[[2]], nn = Max[24, Round[fac sg[[3]]]], ch, yv, dyv, ys0, AN, phi, phis, a0, lsf = <||>, first},
      first = xa == 0; ch = cheb[nn, xa, xb];
      yv = ch["y"] + I kap ch["y"] (ymax - ch["y"])/ymax; dyv = 1 + I kap (ymax - 2 ch["y"])/ymax; ys0 = xa + I kap xa (ymax - xa)/ymax;
      If[AnyTrue[Range[n], chi[[#]] == 1 && ! isColl[unitOf[[#]]] && Min[Re[N[(Rc[[#]] /. s23 -> yv)/(Rc[[#]] /. s23 -> 0), 20]]] <= 0 &],
       Print["x200r: radicand ratio leaves Re > 0 on the contour (branch of the twist)"]; Exit[3]];
      AN = Association[KeyValueMap[#1 -> Table[If[#2[[k]] === 0, 0, N[#2[[k]] /. s23 -> yv, wp]], {k, nO + pB + 1}] &, Aser]];
      phi = Table[If[chi[[i]] == 1 && ! isColl[unitOf[[i]]], Sqrt[N[(Rc[[i]] /. s23 -> yv)/(Rc[[i]] /. s23 -> 0), wp]], ConstantArray[1, nn]], {i, n}];
      phis = Table[If[chi[[i]] == 1 && ! isColl[unitOf[[i]]] && ! first, Sqrt[N[(Rc[[i]] /. s23 -> ys0)/(Rc[[i]] /. s23 -> 0), wp]], 1], {i, n}];
      a0[i_, j_] := If[KeyExistsQ[AN, {i, j}], AN[{i, j}][[1]] ConstantArray[1, nn], ConstantArray[0, nn]];
      Do[With[{b = units[[u]]}, lsf[u] = LinearSolve[ArrayFlatten[Table[If[i == j, IdentityMatrix[nn], 0] - ch["Q"] . DiagonalMatrix[dyv a0[b[[i]], b[[j]]]],
            {i, Length[b]}, {j, Length[b]}]]]], {u, Length[collB]}];
      Do[Module[{U0 = Bl[lam], dq, Na, nA = kmax - kmin + pB, gq = <||>, g0q, res0 = 0},
         dq = Length[First[U0]];
         Na = Table[Map[If[# === 0, 0, SeriesCoefficient[#, {eps, 0, k}]] &, Together[cf["JlE"][lam] - lam eps IdentityMatrix[dq]], {2}], {k, 0, nA}];
         If[AnyTrue[Flatten[Table[If[i >= cq, Na[[1, i, cq]], 0], {i, dq}, {cq, dq}]], # =!= 0 &], Print["eps^0 nilpotent part not strictly upper triangular"]; Exit[3]];
         g0q = If[first, Table[N[Map[If[# === 0, 0, SeriesCoefficient[#, {eps, 0, a}]] &, U0[[All, cq]]], wp], {cq, dq}, {a, 0, nA}],
           Table[endv[{lam, cq, a}], {cq, dq}, {a, 0, nA}]];
         Do[Do[Module[{g = ConstantArray[0, {n, nn}], src},
             src = If[a == 0, ConstantArray[0, {n, nn}], -lam (# / yv) & /@ gq[{cq, a - 1}]];
             Do[KeyValueMap[Function[{ij, vs}, If[vs[[k + 1]] =!= 0, src[[ij[[1]]]] += vs[[k + 1]] gq[{cq, a - k}][[ij[[2]]]]]], AN], {k, 1, a}];
             Do[If[Na[[k + 1, i, cq]] =!= 0, src -= N[Na[[k + 1, i, cq]], wp] ((# / yv) & /@ gq[{i, a - k}])], {k, 0, a}, {i, dq}];
             Do[With[{b = units[[u]]},
               If[isColl[u],
                Module[{Fb = Table[Module[{Fi = src[[i]]}, Do[If[ij[[1]] == i && unitOf[[ij[[2]]]] != u, Fi += AN[ij][[1]] g[[ij[[2]]]]], {ij, e0}]; Fi], {i, b}], G},
                 G = Flatten[Table[g0q[[cq, a + 1, b[[q]]]] + ch["Q"] . (dyv Fb[[q]]), {q, Length[b]}]];
                 (* x200x: a right-hand side that contains zeros with an accuracy tag has precision 0, and the LinearSolveFunction then returns
                    exact zeros for the whole unit (F67, column 5 at the lowest order); such a vector is passed with the working precision *)
                 If[Precision[G] <= 0 && AnyTrue[G, # != 0 &],
                  x200xN[[1]]++; If[AllTrue[lsf[u][G], # === 0 &], x200xN[[2]]++; AppendTo[x200xL, {u, cq, a}]]; G = SetPrecision[G, wp]];
                 G = lsf[u][G];
                 Do[g[[b[[q]]]] = G[[(q - 1) nn + Range[nn]]], {q, Length[b]}]],
                Module[{i = b[[1]], F},
                 F = src[[i]];
                 Do[If[ij[[1]] == i, F += AN[ij][[1]] g[[ij[[2]]]]], {ij, e0}];
                 If[first, res0 = Max[res0, Abs[(yv[[-1]] F[[-1]] yv[[-2]] - yv[[-2]] F[[-2]] yv[[-1]])/(yv[[-2]] - yv[[-1]])]/Max[1, Max[Abs[yv F]]]]];
                 g[[i]] = (g0q[[cq, a + 1, i]] phis[[i]] + ch["Q"] . (dyv phi[[i]] F))/phi[[i]]]]], {u, uord}];
             gq[{cq, a}] = g], {cq, dq}], {a, 0, nA}];
         Do[endv[{lam, cq, a}] = (ch["ev1"] . #) & /@ gq[{cq, a}], {cq, dq}, {a, 0, nA}];
         If[first, res0L[lam] = res0]], {lam, lams}]], {sg, segs}];
   Association[Table[lam -> <|"vals" -> {ymax -> Table[endv[{lam, cq, a}], {cq, Length[First[Bl[lam]]]}, {a, 0, kmax - kmin + pB}]}, "res0" -> res0L[lam]|>, {lam, lams}]]];
x200xN = {0, 0}; x200xL = {};
fromF = SelectFirst[args, StringStartsQ[#, "from="] &, None];
r1 = If[fromF =!= None, With[{tf = Get[odir <> "Kfam/" <> StringDrop[fromF, 5]]}, If[tf["gauge264"] =!= gq264 || tf["digits"] =!= wp || tf["ys"] =!= ys, Print["from file: gauge, digits or endpoint differ"]; Exit[2]];
     Association[Table[lam -> <|"vals" -> tf["g"][lam], "res0" -> 0|>, {lam, lams}]]], transport[1]]; stamp["transport at N_s = ", segs[[All, 3]], " nodes", If[fromF =!= None, " (read from " <> StringDrop[fromF, 5] <> ")", ""]];
stamp["x200x: unit right-hand sides of precision 0: ", x200xN[[1]], "; of these the plain solve returns zeros: ", x200xN[[2]], "; {unit, column, order} ", Short[Union[x200xL], 3], "; components of these units ", units[[Union[x200xL[[All, 1]]]]]];
r2 = If[fromF =!= None, r1, transport[3/4]]; stamp["transport at 3/4 N_s nodes"];
Do[stamp["class ", lam, ": residue of the integrands at 0 (relative) ", ScientificForm[r1[lam]["res0"], 3], "; node-number difference per order at y = ", ymax, ": ",
   ScientificForm[Max[Abs[#]], 3] & /@ ((ymax /. r1[lam]["vals"]) - (ymax /. r2[lam]["vals"])), "; relative per column ",
   With[{v1 = ymax /. r1[lam]["vals"], v2 = ymax /. r2[lam]["vals"]}, Table[ScientificForm[N[Max[Abs[Flatten[v1[[q]] - v2[[q]]]]]/Max[10^-300, Max[Abs[Flatten[v1[[q]]]]]], 3], 3], {q, Length[v1]}]]], {lam, lams}];
(* assembly: ht(y_e) = Bal Sum_lam y_e^(lam eps) g_lam,  M_S = diag(1/c_b0) T ht;  omega = K . Disc M *)
kfileA = SelectFirst[args, StringStartsQ[#, "kfile="] &, None];   (* x200gch: amplitude coefficients of other channels on the same masters *)
kfa = Get[If[kfileA === None, odir <> "Kfam/" <> fam <> sufK <> ".m", odir <> StringDrop[kfileA, 6]]];
If[kfileA =!= None && kfa["Masters"] =!= Get[odir <> "Kfam/" <> fam <> sufK <> ".m"]["Masters"], Print["kfile: master list differs from the production amplitude file"]; Exit[2]];
full = kfa["Masters"]; idxS = dsc["Idx"][[S]];
If[If[nbq, Get[odir <> "Kfam/" <> fam <> "_sl_b0.m"]["Masters"], b0["Masters"]][[S]] =!= full[[idxS]], Print["master lists of the subsystem and of the amplitude file differ"]; Exit[2]];
If[nbq && S =!= Range[Length[Ainv]], Print["numerator basis: subsystem is not the whole discontinuity system"]; Exit[2]];
lowE[x_] := If[x === 0, Infinity, Exponent[Normal[Series[x, {eps, 0, 0}]] + eps^99, eps, Min]];
colKeyQ[key_] := ListQ[key] && Length[key] == 3 && ListQ[key[[3]]] && Length[key[[3]]] == 4 && key[[3, 2]] == 0 && key[[3, 3]] == 0 && key[[3, 4]] == 0 && MemberQ[{"qq_UU", "qqbar_UU"}, key[[1]]];
resOf[rr_, colQ_: False] := Module[{res = <||>, wcache = <||>},   (* x200v: assembly for a given transport result *)
Do[Module[{Dm, pT, ht, fv, fser, fvS, om, htS, omc = None},
   Dm = Together[If[nbq, Ainv /. s23 -> ye, IdentityMatrix[n]] . DiagonalMatrix[1/cb] . (T /. s23 -> ye) . (Bal /. s23 -> ye)];
   pT = Max[0, -Min[lowE /@ Flatten[Dm]]];
   ht = Sum[Module[{vq = ye /. rr[lam]["vals"], dq = Length[First[Bl[lam]]], Gm, Nl, Ey, cv},
      Gm = Transpose[Table[Sum[eps^(a + sh - pB) vq[[cq, a + 1]], {a, 0, kmax - kmin + pB}], {cq, dq}]];
      Nl = Together[cf["JlE"][lam] - lam eps IdentityMatrix[dq]];
      Ey = IdentityMatrix[dq] + Sum[MatrixPower[Nl Log[ye], pw]/pw!, {pw, 1, dq - 1}];
      cv = Sum[eps^o cvals[[o - kmin + 1]][[off[lam] + Range[dq]]], {o, kmin, kmax}];
      Exp[lam eps Log[ye]] Gm . (Ey . cv)], {lam, lams}];
   ht = (10^xq) ht;   (* x200n: back to the frame of Bal *)
   If[gq264, ht = (Bg /. s23 -> ye) . ht];   (* x200p: ht = B g *)
   fv = Dm . ht;
   fser = Table[With[{sr = Normal[Series[fv[[i]], {eps, 0, kmax + sh - pT}]]}, Table[Coefficient[sr, eps, o], {o, kmin + sh - pT, kmax + sh - pT}]], {i, n}];
   fvS = Table[Sum[eps^o fser[[i, o - (kmin + sh - pT) + 1]], {o, kmin + sh - pT, kmax + sh - pT}], {i, n}];
   (* x200g: omega = w . ht, w = K . Dm exact (to eps^(kmax - kmin - P)), ht from eps^(kmin + sh) to eps^(kmax + sh) *)
   htS = Table[With[{sr = Normal[Series[ht[[i]], {eps, 0, kmax + sh}]]}, Sum[eps^o Coefficient[sr, eps, o], {o, kmin + sh, kmax + sh}]], {i, n}];
   om = Association[KeyValueMap[Function[{key, kv}, Module[{wv = Together[Together[kv[[idxS]] /. s23 -> ye] . Dm], P, wS, sr},
        P = Max[0, -Min[lowE /@ wv]];
        wS = Map[If[# === 0, 0, Normal[Series[#, {eps, 0, kmax - kmin - P}]]] &, wv]; If[colQ && colKeyQ[key], wcache[key] = {P, wS}];
        sr = Expand[wS . htS];
        key -> <|"exactTo" -> kmax + sh - P, "P" -> P, "ser" -> Table[{o, Chop[Coefficient[sr, eps, o], 10^-(wp - 15)]}, {o, kmin + sh - P, kmax + sh - P}]|>]], kfa["K"]]];
   If[colQ, omc = Association[Flatten[Table[Module[{vq = ye /. rr[lam]["vals"], dq = Length[First[Bl[lam]]], Gm, Nl, Ey},
        Gm = Transpose[Table[Sum[eps^(a + sh - pB) vq[[cq, a + 1]], {a, 0, kmax - kmin + pB}], {cq, dq}]];
        Nl = Together[cf["JlE"][lam] - lam eps IdentityMatrix[dq]];
        Ey = IdentityMatrix[dq] + Sum[MatrixPower[Nl Log[ye], pw]/pw!, {pw, 1, dq - 1}];
        Table[Module[{hq = (10^xq) (Exp[lam eps Log[ye]] (Gm . Ey[[All, q]]))},
          If[gq264, hq = (Bg /. s23 -> ye) . hq];
          hq = Table[If[hq[[i]] === 0, 0, Normal[Series[hq[[i]], {eps, 0, kmax - kmin + sh}]]], {i, n}];
          {lam, q} -> <|"c" -> Table[{o, cvals[[o - kmin + 1]][[off[lam] + q]]}, {o, kmin, kmax}],
            "om" -> Association[KeyValueMap[Function[{key, pw}, With[{sr = Expand[pw[[2]] . hq]}, key -> Table[{o, Coefficient[sr, eps, o]}, {o, sh - pB - pw[[1]], kmax - kmin + sh - pw[[1]]}]]], wcache]]|>], {q, dq}]], {lam, lams}]]]];
   res[ye] = <|"pT" -> pT, "f" -> fser, "ht" -> Table[Coefficient[htS[[i]], eps, o], {i, n}, {o, kmin + sh, kmax + sh}], "omega" -> om, "omcol" -> omc|>;
   stamp["y = ", ye, ": eps poles of diag(1/c) T Bal ", pT, "; masters exact to eps^", kmax + sh - pT, "; ", Length[om], " structures, exact to eps^",
    MinMax[Values[om][[All, "exactTo"]]]]], {ye, ys}]; res];
res = resOf[r1, True]; res2 = If[fromF =!= None, res, resOf[r2]];
Module[{o1 = res[ymax]["omega"], o2 = res2[ymax]["omega"], w = {0, None}, fd},
  KeyValueMap[Function[{k, v}, With[{s1 = Association[Rule @@@ v["ser"]], s2 = Association[Rule @@@ o2[k]["ser"]]},
      Do[With[{d = Abs[N[Lookup[s1, j, 0] - Lookup[s2, j, 0], 20]]/Max[1, Abs[N[Lookup[s1, j, 0], 20]]]}, If[d > w[[1]], w = {d, {k, j}}]], {j, Select[Keys[s1], # <= v["exactTo"] &]}]]], o1];
  fd = Table[Round[Log10[Max[10^-99, Max[Abs[N[res[ymax]["f"][[All, o]] - res2[ymax]["f"][[All, o]], 20]]]]], 0.1], {o, Length[First[res[ymax]["f"]]]}];
  stamp["x200v accuracy on the result (N_s against 3/4 N_s): masters log10 max |df| per order ", fd, "; omega largest |d omega|/max(1, |omega|) ",
   ScientificForm[w[[1]], 3], " at ", w[[2]]]];
Put[<|"ys" -> ys, "nodes" -> segs, "digits" -> wp, "lams" -> lams, "kmin" -> kmin, "kmax" -> kmax, "shift" -> sh, "gauge264" -> gq264, "pB" -> pB, "contour" -> kap, "g" -> Association[Table[lam -> r1[lam]["vals"], {lam, lams}]],
   "res" -> res|>, kf["_tr200.m.tmp" <> ToString[$ProcessID]]];
If[FileExistsQ[kf["_tr200.m." <> tag]], DeleteFile[kf["_tr200.m." <> tag]]]; RenameFile[kf["_tr200.m.tmp" <> ToString[$ProcessID]], kf["_tr200.m." <> tag]];   (* x200v: tagged output *)
stamp["done"];
