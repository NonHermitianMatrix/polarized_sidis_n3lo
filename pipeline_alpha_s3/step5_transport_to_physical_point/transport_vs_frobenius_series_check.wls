(* x343b_frobht (2026-12-17, notes item 244(ah)): the transport near s23 = 0 against the Frobenius series of the same frame solution,
   component by component in the frame basis.  ht(y) = y^(lam eps) (G_0 + y G_1 + y^2 G_2) c with G_0 = Bl, (k - R) G_k + G_k J =
   Sum_(i<k) A_(k-1-i) G_i order by order in eps (M = R/y + A_0 + A_1 y + ..), compared with the key "ht" of a transport file whose
   endpoint y is small (relative error of the series y^3).  Prints the frame components whose values differ.
   usage: transport_vs_frobenius_series_check.wls F suf tfile   (Bal must be the identity; one class) *)
$HistoryLength = 0; $MaxExtraPrecision = 4000; t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; suf = args[[2]];
kf[x_] := odir <> "Kfam/" <> fam <> suf <> x;
gfr = Get[kf["_gframe.m"]]; M = gfr["M"]; n = Length[M];
cf = Get[kf["_c166q.m"]]; lams = cf["lams"]; Bl = cf["Bl"]; kmin = cf["kmin"];
If[(cf["Bal"] /. y -> s23) =!= IdentityMatrix[n] || Length[lams] != 1, Print["balance is not the identity, or several classes"]; Exit[2]];
tr = Get[odir <> "Kfam/" <> args[[3]]]; ye = First[tr["ys"]]; htT = First[Values[tr["res"]]]["ht"];
cvals = Block[{$MaxExtraPrecision = 200}, N[cf["c"] /. Dispatch[Normal[cf["G1"]]] /. Dispatch[Normal[cf["IW"]]] /. Dispatch[Normal[cf["IWB"]]], 60]];
nO = Length[cvals]; ord = nO - 1;
lser[e_] := If[e === 0, {0, 0, 0}, With[{sr = Series[e, {s23, 0, 1}]}, {SeriesCoefficient[sr, -1], SeriesCoefficient[sr, 0], SeriesCoefficient[sr, 1]}]];
ms = Map[lser, M, {2}];
eser[e_] := Which[e === 0, ConstantArray[0, ord + 1], FreeQ[e, eps], PadRight[{e}, ord + 1], True, With[{sr = Series[e, {eps, 0, ord}]}, Table[SeriesCoefficient[sr, k], {k, 0, ord}]]];
ek[m_] := Transpose[Map[eser, Together[m], {2}], {2, 3, 1}];
Rk = ek[ms[[All, All, 1]]]; A0k = ek[ms[[All, All, 2]]]; A1k = ek[ms[[All, All, 3]]];
lam = lams[[1]]; U0 = Bl[lam]; dq = Length[First[U0]]; J = cf["JlE"][lam];
If[Together[J - lam eps IdentityMatrix[dq]] =!= ConstantArray[0, {dq, dq}], Print["J is not lam eps"]; Exit[2]];
U0k = ek[U0];
conv[Xk_, Yk_, a_] := Sum[Xk[[k + 1]] . Yk[[a - k + 1]], {k, 0, a}];
solve[kk_, rhs_] := Module[{inv = Inverse[kk IdentityMatrix[n] - Rk[[1]]], out = {}},   (* (kk + lam eps - R) U = rhs, order by order *)
   Do[AppendTo[out, inv . (rhs[[a + 1]] + Sum[Rk[[k + 1]] . out[[a - k + 1]], {k, 1, a}] - If[a >= 1, lam out[[a]], 0])], {a, 0, ord}]; out];
U1k = solve[1, Table[conv[A0k, U0k, a], {a, 0, ord}]];
U2k = solve[2, Table[conv[A0k, U1k, a] + conv[A1k, U0k, a], {a, 0, ord}]];
stamp[fam, ": ", n, " components, class ", lam, ", d = ", dq, "; endpoint y = ", ye, "; orders of c: eps^", kmin, " .. eps^", kmin + nO - 1];
ly = N[Log[ye], 60]; yn = N[ye, 60];
Gk = Table[U0k[[a + 1]] + yn U1k[[a + 1]] + yn^2 U2k[[a + 1]], {a, 0, ord}];
(* ht_o = Sum_(a + j + p = o - kmin) (lam ly)^p/p! G_a c_j *)
htF = Table[Sum[If[0 <= o - kmin - a - (j - 1), (lam ly)^(o - kmin - a - (j - 1))/(o - kmin - a - (j - 1))! (Gk[[a + 1, i]] . cvals[[j]]), 0], {a, 0, ord}, {j, nO}], {i, n}, {o, kmin, kmin + nO - 1}];
bad = {};
Do[Module[{d = Table[Abs[htF[[i, q]] - htT[[i, q]]]/Max[Abs[htF[[i, q]]], Abs[htT[[i, q]]], 10^-900], {q, Min[5, nO]}]},
   If[Max[d] > 10^-3, AppendTo[bad, i];
    Print["component ", i, ": relative difference per order (eps^", kmin, " ..) ", InputForm[N[d, 3]], "; series ", InputForm[N[htF[[i, 1 ;; 3]], 6]], "; transport ", InputForm[N[htT[[i, 1 ;; 3]], 6]]]]], {i, n}];
stamp["components that differ (first five orders, > 1e-3): ", bad, "; agree: ", n - Length[bad]];
