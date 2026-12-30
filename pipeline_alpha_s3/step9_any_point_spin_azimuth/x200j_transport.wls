(* x200j_transport (2026-12-14, notes item 242(af)) = x200i with $MaxExtraPrecision = 60 for the substitution into c.  c carries exact
   constant combinations that vanish identically but are not simplified (e.g. Log[49]/a - 2 Log[7]/a); meeting the 42-digit word values,
   each is numericized and, being zero, re-evaluated with extra precision up to $MaxExtraPrecision (4000 digits) - F12, F20: > 35 min at
   that line, F11 printed N::meprec there.  With 60 a vanishing combination is 0 with accuracy ~100, beyond the 42 digits of the words. *)
(* x200i_transport (2026-12-14, notes item 242(af)) = x200h with the word values substituted through Dispatch tables.  c /. (list of
   10^5 rules) scans every subexpression against the rules in sequence: F43 1650 s for 18041 words, F11 and F12 (92042, 117084 words)
   > 6 h at that line; the hashed table is one pass over c.  Same values, same output. *)
(* x200h_transport = x200g with the precision upgrade restricted to stored words below 30 digits (x200g re-evaluated all, changes 1e-37). *)
(* x200g_transport (2026-12-14, notes item 242(u)) = x200f with the exact order of omega from the combined row: omega_key = w . ht,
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
kf[x_] := odir <> "Kfam/" <> fam <> suf <> x;
gfr = Get[kf["_gframe.m"]]; If[gfr["pole0"] > 1, Print["frame not Fuchsian at s23 = 0"]; Exit[2]];
M = gfr["M"]; T = gfr["T"]; S = gfr["S"]; Rc = gfr["Rc"]; n = Length[M];
b0 = Get[kf["_b0.m"]]; cb = b0["c"][[S]]; dsc = Get[kf["_disc.m"]];
If[! FileExistsQ[kf["_c166q.m"]], Print["no step-4 file ", kf["_c166q.m"]]; Exit[3]];
cf = Get[kf["_c166q.m"]]; lams = cf["lams"]; Bl = cf["Bl"]; kmin = cf["kmin"]; Bal = cf["Bal"] /. y -> s23;
(* Jordan classes allowed (x200d) *)
g1hp = {};
(* x200e: the words are evaluated by the Taylor transport of x217_mpl2.m (gEval, copied unchanged): the triangular system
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
If[pg > 0, Get[odir <> "gpl_intc.m"]; Get[odir <> "gpl2.m"];
  Module[{g1s = Union[Cases[cf["c"], G1[_], Infinity]], hjs, reg, vals},
   hjs = Select[g1s, ! FreeQ[#, "HJ"] &]; g1s = Complement[g1s, hjs];
   nAll = Length[g1s]; g1s = Select[g1s, Precision[# /. cf["G1"]] < 30 &];   (* x200h: stored step-4 values with >= 30 digits are kept *)
   Print["x200h: words with stored precision < 30 (re-evaluated): ", Length[g1s], " of ", nAll];
   reg = Association[Table[g -> gclean[regG[g[[1]]]], {g, g1s}]];
   vals = With[{need = DeleteCases[Union[Flatten[Keys /@ Values[reg], 1]], {}]}, Association[Thread[need -> gEvalC[need, pg]]]];
   g1hp = Normal[Association[Table[g -> Chop[Total[KeyValueMap[#2 If[#1 === {}, 1, vals[#1]] &, reg[g]]], 10^-(pg - 5)], {g, g1s}]]];
   stamp["words re-evaluated at precision goal ", pg, ": ", Length[g1s], " (", Length[hjs], " transport coefficients kept); max change against the stored values ",
    ScientificForm[Max[Append[Abs[N[(g1s /. g1hp) - (g1s /. cf["G1"]), 30]], 0]], 3]]]];
cvals = Block[{$MaxExtraPrecision = 60}, cf["c"] /. Dispatch[g1hp] /. Dispatch[Normal[cf["G1"]]] /. Dispatch[Normal[cf["IW"]]] /. Dispatch[Normal[cf["IWB"]]]];   (* x200j *)   (* x200i: hashed rules *) If[KeyExistsQ[cf, "kmaxc"], cvals = Take[cvals, cf["kmaxc"] - kmin + 1]];
nO = Length[cvals]; kmax = kmin + nO - 1; sh = Lookup[cf, "shift", 0];
nbq = suf === "_slnb"; sufK = If[nbq, "_sl", suf]; If[nbq, Ainv = Get[odir <> "Kfam/" <> fam <> "_sl_nb.m"]["Ainv"]];
dl = Length[First[Bl[#]]] & /@ lams; off = Association[Thread[lams -> Most[Prepend[Accumulate[dl], 0]]]];
stamp[fam, suf, ": ", n, " masters; classes ", Thread[lams -> dl], "; c at eps^", kmin, " .. eps^", kmax, "; balance at 0: ", Bal =!= IdentityMatrix[n]];
A = If[Bal === IdentityMatrix[n], M, Together[Inverse[Bal] . (M . Bal - D[Bal, s23])]];
(* eps expansion of A, orders 0 .. nO *)
nz = Select[Flatten[Table[{i, j}, {i, n}, {j, n}], 1], A[[#[[1]], #[[2]]]] =!= 0 &];
serE[e_] := Module[{sr = Series[e, {eps, 0, nO}]}, If[Head[sr] =!= SeriesData, {Together[e]},
    If[sr[[4]] < 0, Print["negative eps power in the frame matrix"]; Exit[2]];
    Table[Together[SeriesCoefficient[sr, k]], {k, 0, nO}]]];
Aser = Association[(# -> PadRight[serE[A[[#[[1]], #[[2]]]]], nO + 1]) & /@ nz];
stamp["frame matrix expanded in eps: ", Length[nz], " non-zero entries"];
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
If[! AcyclicGraphQ[ug], Print["eps^0 coupling between units is cyclic: not implemented here"]; Exit[3]];
uord = TopologicalSort[ug];
stamp["eps^0 part: ", Length[collB], " blocks solved as units (sizes ", Length /@ collB, "), twist on ", Total[chi[[Flatten[units[[Length[collB] + 1 ;;]]]]]],
  " single components, ", Length[e0], " couplings"];
If[AnyTrue[Select[Flatten[units[[Length[collB] + 1 ;;]]], chi[[#]] == 1 &], Function[i, (Rc[[i]] /. s23 -> 0) == 0 ||
      Select[Cases[NSolve[Rc[[i]] == 0, s23, Reals], (s23 -> v_) :> v], 0 < # <= ymax &] =!= {}]],
  Print["a radicand vanishes at 0 or changes sign on [0, ymax]: not implemented here"]; Exit[3]];
(* Chebyshev machinery on [0, ymax], first-kind nodes *)
cheb[nn_] := Module[{th = N[Pi (2 Range[nn] - 1)/(2 nn), wp], x, Cm, b, Q, ev},
   x = Cos[th]; Cm = N[2/nn, wp] Table[Cos[m th], {m, 0, nn - 1}];
   (* cumulative integral from -1: node values -> coefficients b_0..b_nn -> values at nodes *)
   Q = Module[{a = Cm, bm, b0r}, bm = Table[(If[m - 1 >= 0, a[[m]], 0] - If[m + 1 <= nn - 1, a[[m + 2]], 0])/(2 m), {m, 1, nn}];
     b0r = -2 Sum[(-1)^m bm[[m]], {m, 1, nn}];
     <|"nodes" -> (Outer[Times, ConstantArray[1, nn], b0r/2] + Sum[Outer[Times, Cos[m th], bm[[m]]], {m, 1, nn}]) ymax/2|>];
   ev[xe_] := (Join[{1/2}, Table[ChebyshevT[m, xe], {m, 1, nn - 1}]] . Cm);
   <|"y" -> ymax (1 + x)/2, "Q" -> Q["nodes"], "ev" -> ev|>];
(* one transport at nn nodes: returns per class lam the values g_n(y_e) for every evaluation point *)
transport[nn_] := Module[{ch = cheb[nn], yv, AN, phi, lsf = <||>, a0, out = <||>},
   yv = ch["y"];
   AN = Association[KeyValueMap[#1 -> Table[If[#2[[k]] === 0, 0, N[#2[[k]] /. s23 -> yv, wp]], {k, nO + 1}] &, Aser]];
   phi = Table[If[chi[[i]] == 1 && ! isColl[unitOf[[i]]], Sqrt[N[(Rc[[i]] /. s23 -> yv)/(Rc[[i]] /. s23 -> 0), wp]], ConstantArray[1, nn]], {i, n}];
   a0[i_, j_] := If[KeyExistsQ[AN, {i, j}], AN[{i, j}][[1]] ConstantArray[1, nn], ConstantArray[0, nn]];
   Do[With[{b = units[[u]]}, lsf[u] = LinearSolve[ArrayFlatten[Table[If[i == j, IdentityMatrix[nn], 0] - ch["Q"] . DiagonalMatrix[a0[b[[i]], b[[j]]]],
         {i, Length[b]}, {j, Length[b]}]]]], {u, Length[collB]}];
   Do[Module[{U0 = Bl[lam], dq, Na, nA = kmax - kmin, gq = <||>, g0q, res0 = 0},
      dq = Length[First[U0]];
      Na = Table[Map[If[# === 0, 0, SeriesCoefficient[#, {eps, 0, k}]] &, Together[cf["JlE"][lam] - lam eps IdentityMatrix[dq]], {2}], {k, 0, nA}];
      If[AnyTrue[Flatten[Table[If[i >= cq, Na[[1, i, cq]], 0], {i, dq}, {cq, dq}]], # =!= 0 &], Print["eps^0 nilpotent part not strictly upper triangular"]; Exit[3]];
      g0q = Table[N[Map[If[# === 0, 0, SeriesCoefficient[#, {eps, 0, a}]] &, U0[[All, cq]]], wp], {cq, dq}, {a, 0, nA}];
      Do[Do[Module[{g = ConstantArray[0, {n, nn}], src},
          src = If[a == 0, ConstantArray[0, {n, nn}], -lam (# / yv) & /@ gq[{cq, a - 1}]];
          Do[KeyValueMap[Function[{ij, vs}, If[vs[[k + 1]] =!= 0, src[[ij[[1]]]] += vs[[k + 1]] gq[{cq, a - k}][[ij[[2]]]]]], AN], {k, 1, a}];
          Do[If[Na[[k + 1, i, cq]] =!= 0, src -= N[Na[[k + 1, i, cq]], wp] ((# / yv) & /@ gq[{i, a - k}])], {k, 0, a}, {i, dq}];
          Do[With[{b = units[[u]]},
            If[isColl[u],
             Module[{Fb = Table[Module[{Fi = src[[i]]}, Do[If[ij[[1]] == i && unitOf[[ij[[2]]]] != u, Fi += AN[ij][[1]] g[[ij[[2]]]]], {ij, e0}]; Fi], {i, b}], G},
              G = lsf[u][Flatten[Table[g0q[[cq, a + 1, b[[q]]]] + ch["Q"] . Fb[[q]], {q, Length[b]}]]];
              Do[g[[b[[q]]]] = G[[(q - 1) nn + Range[nn]]], {q, Length[b]}]],
             Module[{i = b[[1]]},
              F = src[[i]];
              Do[If[ij[[1]] == i, F += AN[ij][[1]] g[[ij[[2]]]]], {ij, e0}];
              res0 = Max[res0, Abs[(yv[[-1]] F[[-1]] yv[[-2]] - yv[[-2]] F[[-2]] yv[[-1]])/(yv[[-2]] - yv[[-1]])]/Max[1, Max[Abs[yv F]]]];
              g[[i]] = (g0q[[cq, a + 1, i]] + ch["Q"] . (phi[[i]] F))/phi[[i]]]]], {u, uord}];
          gq[{cq, a}] = g], {cq, dq}], {a, 0, nA}];
      out[lam] = <|"vals" -> Table[ye -> Table[ch["ev"][2 ye/ymax - 1] . # & /@ gq[{cq, a}], {cq, dq}, {a, 0, nA}], {ye, ys}], "res0" -> res0|>], {lam, lams}];
   out];
r1 = transport[nN]; stamp["transport at ", nN, " nodes"];
r2 = transport[Round[3 nN/4]]; stamp["transport at ", Round[3 nN/4], " nodes"];
Do[stamp["class ", lam, ": residue of the integrands at 0 (relative) ", ScientificForm[r1[lam]["res0"], 3], "; node-number difference per order at y = ", ymax, ": ",
   ScientificForm[Max[Abs[#]], 3] & /@ ((ymax /. r1[lam]["vals"]) - (ymax /. r2[lam]["vals"]))], {lam, lams}];
(* assembly: ht(y_e) = Bal Sum_lam y_e^(lam eps) g_lam,  M_S = diag(1/c_b0) T ht;  omega = K . Disc M *)
kfa = Get[odir <> "Kfam/" <> fam <> sufK <> ".m"]; full = kfa["Masters"]; idxS = dsc["Idx"][[S]];
If[If[nbq, Get[odir <> "Kfam/" <> fam <> "_sl_b0.m"]["Masters"], b0["Masters"]][[S]] =!= full[[idxS]], Print["master lists of the subsystem and of the amplitude file differ"]; Exit[2]];
If[nbq && S =!= Range[Length[Ainv]], Print["numerator basis: subsystem is not the whole discontinuity system"]; Exit[2]];
lowE[x_] := If[x === 0, Infinity, Exponent[Normal[Series[x, {eps, 0, 0}]] + eps^99, eps, Min]];
res = <||>;
Do[Module[{Dm, pT, ht, fv, fser, fvS, om, htS},
   Dm = Together[If[nbq, Ainv /. s23 -> ye, IdentityMatrix[n]] . DiagonalMatrix[1/cb] . (T /. s23 -> ye) . (Bal /. s23 -> ye)];
   pT = Max[0, -Min[lowE /@ Flatten[Dm]]];
   ht = Sum[Module[{vq = ye /. r1[lam]["vals"], dq = Length[First[Bl[lam]]], Gm, Nl, Ey, cv},
      Gm = Transpose[Table[Sum[eps^(a + sh) vq[[cq, a + 1]], {a, 0, kmax - kmin}], {cq, dq}]];
      Nl = Together[cf["JlE"][lam] - lam eps IdentityMatrix[dq]];
      Ey = IdentityMatrix[dq] + Sum[MatrixPower[Nl Log[ye], pw]/pw!, {pw, 1, dq - 1}];
      cv = Sum[eps^o cvals[[o - kmin + 1]][[off[lam] + Range[dq]]], {o, kmin, kmax}];
      Exp[lam eps Log[ye]] Gm . (Ey . cv)], {lam, lams}];
   fv = Dm . ht;
   fser = Table[With[{sr = Normal[Series[fv[[i]], {eps, 0, kmax + sh - pT}]]}, Table[Coefficient[sr, eps, o], {o, kmin + sh - pT, kmax + sh - pT}]], {i, n}];
   fvS = Table[Sum[eps^o fser[[i, o - (kmin + sh - pT) + 1]], {o, kmin + sh - pT, kmax + sh - pT}], {i, n}];
   (* x200g: omega = w . ht, w = K . Dm exact (to eps^(kmax - kmin - P)), ht from eps^(kmin + sh) to eps^(kmax + sh) *)
   htS = Table[With[{sr = Normal[Series[ht[[i]], {eps, 0, kmax + sh}]]}, Sum[eps^o Coefficient[sr, eps, o], {o, kmin + sh, kmax + sh}]], {i, n}];
   om = Association[KeyValueMap[Function[{key, kv}, Module[{wv = Together[Together[kv[[idxS]] /. s23 -> ye] . Dm], P, wS, sr},
        P = Max[0, -Min[lowE /@ wv]];
        wS = Map[If[# === 0, 0, Normal[Series[#, {eps, 0, kmax - kmin - P}]]] &, wv];
        sr = Expand[wS . htS];
        key -> <|"exactTo" -> kmax + sh - P, "P" -> P, "ser" -> Table[{o, Chop[Coefficient[sr, eps, o], 10^-(wp - 15)]}, {o, kmin + sh - P, kmax + sh - P}]|>]], kfa["K"]]];
   res[ye] = <|"pT" -> pT, "f" -> fser, "ht" -> Table[Coefficient[htS[[i]], eps, o], {i, n}, {o, kmin + sh, kmax + sh}], "omega" -> om|>;
   stamp["y = ", ye, ": eps poles of diag(1/c) T Bal ", pT, "; masters exact to eps^", kmax + sh - pT, "; ", Length[om], " structures, exact to eps^",
    MinMax[Values[om][[All, "exactTo"]]]]], {ye, ys}];
Put[<|"ys" -> ys, "nodes" -> nN, "digits" -> wp, "lams" -> lams, "kmin" -> kmin, "kmax" -> kmax, "shift" -> sh, "g" -> Association[Table[lam -> r1[lam]["vals"], {lam, lams}]],
   "res" -> res|>, kf["_tr200.m"]];
stamp["done"];
