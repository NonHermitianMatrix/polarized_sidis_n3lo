(* x225_fuchs0 (2026-12-14): finish the Fuchsification at s23 = 0 of a stored general frame (x152e) whose Lee local step timed out
   (F39 {10,1}, F43 {56,1}, F64 {9,1}, F65 {27,1}: time-out (local) after 3600 s, pole0 = 2, so x166r stops).
   x224_pairdiag on F64 {9,1}: the Sylvester step is regular and takes 1 s (Ma0 = 0, Mb0 = eps times a rational matrix, no resonance,
   Kronecker matrix of full rank).  The hour went into x152e's update pf2 = Apart[Together[entry], s23] of the changed blocks (one
   bivariate common denominator per entry of ~10^3 leaves with eps-dependent letters).
   Here every update keeps the partial-fraction normal form termwise: each term is (s23-free factor) x (s23 part); the Apart of the
   s23 part is memoized (few distinct keys times powers of 1/s23), only the eps coefficients are combined (Together in eps).  Same unique
   normal form, same mathematics as x152e: Lee's local step (lcP, sylvF, locT copied unchanged) on every pair with pole order >= 2 at
   s23 = 0, in Lee's order (distance in a topological order), the gauge T -> T (1 + E_ab tt), Bt -> (1 - E tt)(Bt (1 + E tt) - E tt').
   Block eps shifts again, from the changed entries only, their eps valuation taken termwise (a lower bound); the others have no
   negative eps power after x152e and enter with 0 (also a lower bound), so the shifted system has none.  Exact final check Bs T - T' = T M at three rational points.
   Output Kfam/<fam><suf>_gframe.m (the x152e frame kept as _gframe_x152e.m).   usage: finish_fuchsian_form_at_threshold.wls <fam> <suf> *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; suf = args[[2]];
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
gF = odir <> "Kfam/" <> fam <> suf <> "_gframe.m"; gOld = odir <> "Kfam/" <> fam <> suf <> "_gframe_x152e.m";
If[! FileExistsQ[gOld], CopyFile[gF, gOld]];
g = Get[gOld];
If[g["pole0"] <= 1, stamp["stored frame already Fuchsian at 0"]; Exit[0]];
T = g["T"]; Bt = g["M"]; idx = g["blocks"]; n = Length[T]; K = Length[idx];
Bs = Get[odir <> "Kfam/" <> fam <> suf <> "_b0.m"]["Bs"];
stamp[fam, suf, ": ", n, " masters, ", K, " blocks; stored pole order at 0: ", g["pole0"], "; failed pairs of x152e: ",
  Select[g["pairs"], #[[3]] =!= "Fuchsian" && #[[3]] =!= "local: Fuchsian" &]];
togA[x_] := Together[x, Extension -> Automatic];
(* ---- partial-fraction normal form (x152e) ---- *)
pfTerms[e_] := If[Head[e] === Plus, List @@ e, {e}];
nf[h_] := Together[h/Coefficient[h, s23, Exponent[h, s23]]];
canon[t_] := Module[{fl = Select[FactorList[Denominator[t]], ! FreeQ[#[[1]], s23] &], key},
   key = s23^Exponent[Numerator[t], s23]/(Times @@ (nf[#[[1]]]^#[[2]] & /@ fl));
   {key, Together[t/key]}];
(* termwise: s23-free factor times s23 part; Apart of the s23 part memoized *)
splitT[t_] := With[{l = If[Head[t] === Times, List @@ t, {t}]}, {Times @@ Select[l, FreeQ[#, s23] &], Times @@ Select[l, ! FreeQ[#, s23] &]}];
apK[k_] := apK[k] = (canon /@ DeleteCases[pfTerms[Expand[Apart[k, s23], s23]], 0]);
pfF[e_] := If[e === 0, 0, Module[{acc = Association[]},
    Do[With[{sp = splitT[t]}, Do[acc[kc[[1]]] = Lookup[acc, Key[kc[[1]]], 0] + sp[[1]] kc[[2]], {kc, apK[sp[[2]]]}]],
     {t, DeleteCases[pfTerms[Expand[e, s23]], 0]}];
    Total[KeyValueMap[#1 #2 &, DeleteCases[Together /@ acc, 0]]]]];
pfMF[m_] := Map[pfF, m, {2}];
pfPoles[e_] := Module[{as = Association[]}, If[e =!= 0, Do[Do[If[! FreeQ[fe[[1]], s23], With[{k = nf[fe[[1]]]}, as[k] = Max[Lookup[as, k, 0], fe[[2]]]]],
      {fe, FactorList[Denominator[t]]}], {t, pfTerms[e]}]]; as];
pfPolesM[x_] := Merge[pfPoles /@ Flatten[x], Max];
p0[x_] := Lookup[pfPolesM[x], s23, 0];
(* ---- Lee's local step at s23 = 0 (x152e, unchanged) ---- *)
lcPE[e_, pt_, o_] := If[e === 0, 0, togA[SeriesCoefficient[e /. s23 -> pt + zz, {zz, 0, o}]]];
lcP[x_, pt_, o_] := Map[lcPE[#, pt, o] &, x, {2}];
sylvM[lhs_, R_, mask_, U_] := Module[{eqs, sol},
   eqs = Flatten[MapThread[If[#3, #1 - #2, Nothing] &, {lhs, R, mask}, 2]];
   If[eqs === {}, Return[0 U]];
   sol = Quiet[Solve[eqs == 0, Cases[Flatten[U], _uu]]];
   If[! ListQ[sol] || sol === {} || ! ListQ[sol[[1]]], $Failed, togA[U /. sol[[1]] /. uu[__] -> 0]]];
epsConstJ[M_] := With[{B1 = Together[M/eps]}, If[M =!= 0 M && FreeQ[B1, eps] && FreeQ[B1, s23], With[{jd = Quiet[JordanDecomposition[B1]]},
     If[ListQ[jd] && AllTrue[Flatten[jd], Element[#, Rationals] &], jd, None]], None]];
sylvF[Ma0_, Mb0_, m_, C_, U_] := Module[{na = Length[C], nb = Length[C[[1]]], jb, ja, V, J, Cv, sg, W, Kk, Cw, rh, res},
   jb = epsConstJ[Mb0]; ja = If[jb === None, epsConstJ[Ma0], None];
   res = Which[
     MatrixQ[Mb0] && (Mb0 === 0 Mb0), Transpose[Table[LinearSolve[Ma0 + m IdentityMatrix[na], Transpose[C][[k]]], {k, nb}]],
     jb =!= None, {V, J} = jb; Cv = C . V; sg = ConstantArray[0, {nb, na}];
      Do[sg[[k]] = Together[LinearSolve[Ma0 + (m - eps J[[k, k]]) IdentityMatrix[na], Transpose[Cv][[k]] + If[k > 1, eps J[[k - 1, k]] sg[[k - 1]], 0]]], {k, nb}];
      Together[Transpose[sg] . Inverse[V]],
     ja =!= None, {W, Kk} = ja; Cw = Inverse[W] . C; sg = ConstantArray[0, {na, nb}];
      Do[rh = Cw[[k]] - If[k < na, eps Kk[[k, k + 1]] sg[[k + 1]], 0];
       sg[[k]] = Together[LinearSolve[Transpose[(m + eps Kk[[k, k]]) IdentityMatrix[nb] - Mb0], rh]], {k, na, 1, -1}];
      Together[W . sg],
     True, sylvM[(Ma0 + m IdentityMatrix[na]) . U - U . Mb0, C, ConstantArray[True, {na, nb}], U]];
   If[res === $Failed, Return[$Failed]];
   If[Union[Flatten[Together[((Ma0 + m IdentityMatrix[na]) . res - res . Mb0 - C) /. eps -> 3/17]]] =!= {0}, Print["x152 sylvF: check failed"]; Return[$Failed]];
   togA[res]];
locT[Y_, Ma_, Mb_, pt_, p_] := Module[{na = Length[Y], nb = Length[Y[[1]]], XL, MaL, MbL, tau = Association[], U},
   XL[m_] := XL[m] = lcP[Y, pt, -m]; MaL[j_] := MaL[j] = lcP[Ma, pt, j - 1]; MbL[j_] := MbL[j] = lcP[Mb, pt, j - 1];
   Do[U = Array[uu, {na, nb}];
    tau[m] = sylvF[MaL[0], MbL[0], m, -(XL[m + 1] + Sum[MaL[k - m] . tau[k] - tau[k] . MbL[k - m], {k, m + 1, p - 1}]), U];
    If[tau[m] === $Failed, Return[$Failed, Module]], {m, p - 1, 1, -1}];
   Sum[tau[m]/(s23 - pt)^m, {m, 1, p - 1}]];
(* ---- local reduction of one pair and the gauge update, termwise normal form ---- *)
locPair[a_, b_] := Module[{ia = idx[[a]], ib = idx[[b]], Ma, Mb, tt, Y, p, t1, app, tb},
   Ma = Bt[[ia, ia]]; Mb = Bt[[ib, ib]]; Y = Bt[[ia, ib]]; tt = ConstantArray[0, {Length[ia], Length[ib]}];
   app[x_] := (tt = pfMF[tt + x]; Y = pfMF[Y + Ma . x - x . Mb - D[x, s23]]);
   Do[p = p0[Y]; If[p <= 1, Break[]]; tb = AbsoluteTime[]; t1 = locT[Y, Ma, Mb, 0, p];
    If[t1 === $Failed, Return[{"pole order " <> ToString[p] <> " at 0 not reduced", tt}, Module]];
    stamp["   pole order ", p, ": Sylvester steps ", Round[AbsoluteTime[] - tb], " s"]; tb = AbsoluteTime[];
    app[t1]; stamp["   block updated in normal form: ", Round[AbsoluteTime[] - tb], " s, leaves ", LeafCount[Y]], {20}];
   {If[p0[Y] <= 1, "local: Fuchsian", "local: not Fuchsian at 0"], tt}];
chg = Association[];
upd[a_, b_, tt_] := Module[{ia = idx[[a]], ib = idx[[b]], rs, cs},
   rs = Select[Range[n], Union[T[[#, ia]]] =!= {0} &]; T[[rs, ib]] = pfMF[T[[rs, ib]] + T[[rs, ia]] . tt];
   rs = Select[Range[n], Union[Bt[[#, ia]]] =!= {0} &]; Bt[[rs, ib]] = pfMF[Bt[[rs, ib]] + Bt[[rs, ia]] . tt];
   Do[chg[{i, j}] = True, {i, rs}, {j, ib}];
   cs = Select[Range[n], Union[Bt[[ib, #]]] =!= {0} &]; Bt[[ia, cs]] = pfMF[Bt[[ia, cs]] - tt . Bt[[ib, cs]]];
   Do[chg[{i, j}] = True, {i, ia}, {j, cs}];
   Bt[[ia, ib]] = pfMF[Bt[[ia, ib]] - D[tt, s23]]; Do[chg[{i, j}] = True, {i, ia}, {j, ib}]];
(* ---- Lee's order on the stored frame ---- *)
dep = Flatten[Table[If[a =!= b && Union[Flatten[Bt[[idx[[a]], idx[[b]]]]]] =!= {0}, b -> a, Nothing], {a, K}, {b, K}]];
ord = TopologicalSort[Graph[Range[K], dep]]; pos = Association[Thread[ord -> Range[K]]];
pairs = SortBy[Flatten[Table[If[pos[b] < pos[a], {a, b}, Nothing], {a, K}, {b, K}], 1], {pos[#[[1]]] - pos[#[[2]]], pos[#[[1]]]} &];
log = {};
Do[Module[{a = pr[[1]], b = pr[[2]], ia, ib, r, tb = AbsoluteTime[], pp},
   ia = idx[[a]]; ib = idx[[b]];
   If[Union[Flatten[Bt[[ia, ib]]]] === {0}, Continue[]];
   pp = p0[Bt[[ia, ib]]]; If[pp <= 1, Continue[]];
   stamp["pair ", {a, b}, " ", {Length[ia], Length[ib]}, ": pole order ", pp, " at 0"];
   r = locPair[a, b]; AppendTo[log, {a, b, r[[1]]}];
   stamp["pair ", {a, b}, ": ", r[[1]], " (", Round[AbsoluteTime[] - tb], " s)"];
   If[MatrixQ[r[[2]]], tb = AbsoluteTime[]; upd[a, b, r[[2]]]; stamp["   frame updated: ", Round[AbsoluteTime[] - tb], " s"]]], {pr, pairs}];
stamp["Fuchsification at 0 finished: ", log];
(* ---- block eps shifts from the changed entries ---- *)
ordE[x_] := If[x === 0, Infinity, With[{t = Together[x]}, Exponent[Numerator[t], eps, Min] - Exponent[Denominator[t], eps, Min]]];
(* eps valuation termwise: v(sum) >= min v(term), v(cf key) = v(cf) + v(key); a lower bound keeps the shifted system free of negative powers *)
ordT[x_] := If[x === 0, Infinity, Min[(ordE[#[[1]]] + ordE[#[[2]]]) & /@ (splitT /@ pfTerms[x])]];
nzB[a_, b_] := Union[Flatten[Bt[[idx[[a]], idx[[b]]]]]] =!= {0};
vab[a_, b_] := Min[0, Min[Append[Flatten[Table[If[KeyExistsQ[chg, {i, j}], ordT[Bt[[i, j]]], Infinity], {i, idx[[a]]}, {j, idx[[b]]}]], Infinity]]];
sig = Association[];
Do[sig[a] = Min[0, Min[Append[Table[If[b =!= a && pos[b] < pos[a] && nzB[a, b], sig[b] + vab[a, b], Infinity], {b, K}], Infinity]]], {a, ord}];
sv = ConstantArray[0, n]; Do[sv[[idx[[b]]]] = sig[b], {b, K}];
If[Union[sv] =!= {0},
  T = Table[If[sv[[j]] == 0 || T[[i, j]] === 0, T[[i, j]], pfF[T[[i, j]] eps^sv[[j]]]], {i, n}, {j, n}];
  Bt = Table[If[sv[[j]] == sv[[i]] || Bt[[i, j]] === 0, Bt[[i, j]], pfF[Bt[[i, j]] eps^(sv[[j]] - sv[[i]])]], {i, n}, {j, n}]];
stamp["eps shifts ", Tally[sv], "; lowest eps power of the changed entries now ", Min[Append[ordT[Bt[[Sequence @@ #]]] & /@ Keys[chg], Infinity]]];
pole0 = Max[Append[Values[KeySelect[pfPolesM[Bt], # === s23 &]], 0]];
stamp["pole order of M at s23 = 0: ", pole0];
(* ---- final check, exact at rational points: Bs T - T' = T M (x152e) ---- *)
Module[{pts, ok = True, dT = D[T, s23], sub, Tv},
  pts = Take[Select[{{2/7, 1/13}, {-5/3, 3/17}, {11/9, -2/19}, {13/7, 5/23}, {-1/9, -3/29}, {17/5, 7/31}},
     FreeQ[Quiet[{Bs, T, dT, Bt} /. {s23 -> #[[1]], eps -> #[[2]]}], ComplexInfinity | Indeterminate] &], UpTo[3]];
  Do[sub = {s23 -> p[[1]], eps -> p[[2]]}; Tv = Together[T /. sub];
   ok = ok && Det[Tv] =!= 0 && Union[Flatten[Together[(Bs /. sub) . Tv - Together[dT /. sub] - Tv . Together[Bt /. sub]]]] === {0}, {p, pts}];
  stamp["final check at ", Length[pts], " rational points (s23, eps): ", ok]; If[! ok || Length[pts] < 3, Print["CHECK FAILED"]; Exit[3]]];
If[pole0 > 1, Print["still not Fuchsian at s23 = 0"]; Exit[2]];
Put[Join[g, <|"T" -> T, "M" -> Bt, "pole0" -> pole0, "pairs" -> Join[g["pairs"], log], "shift" -> g["shift"] + sv|>], gF];
stamp["done"];
