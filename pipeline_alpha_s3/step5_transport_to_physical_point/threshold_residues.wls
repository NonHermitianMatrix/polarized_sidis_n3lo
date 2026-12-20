(* x239d_thr = x239c_thr with the substitution into c as in x200j_transport (hashed rules, $MaxExtraPrecision = 60 there: identically
   vanishing exact constant combinations in c otherwise cost up to 4000 extra digits each), 2026-12-14, notes item 242(af). *)
(* x239c_thr = x239b with negative eps powers in the Taylor coefficients A_m (m >= 0) of the frame matrix at 0 (F34: a singular point
   near s23 ~ eps; the expansions in s23 and eps do not commute).  The Frobenius solution at fixed eps is unchanged; in eps orders
   (n - A^(0)_-1) g_(a,n) = Sum_(m>=0) Sum_(k>=-kn) A^(k)_m g_(a-k,n-1-m) + Sum_(k>=1) A^(k)_-1 g_(a-k,n) - lam g_(a-1,n) - Sum_k Na_k g_(.,a-k,n),
   a from -kn n to nA (kn = -lowest eps power of A_m); the residue matrix A_-1 must stay regular in eps.  g_(a,n) is exact for
   a <= nA - kn n, so a term with Taylor order n loses kn n orders of exactness.  kn = 0 reproduces x239b. *)
(* x239b_thr = x239_thr with Nl^0 = 1 (MatrixPower[N, 0] of a singular N fails in Mathematica: all x239 jobs of 2026-12-14 died there) *)
(* x239_thr (2026-12-14, notes item 242(z)): threshold residues of omega_F,key = K . Disc M at s23 = 0, per class lam, from exactly the
   data of the transport x200g (frame, step-4 vector c, numerator basis), so that the distributions belong to the same function as
   Omega at s23 > 0.  Near 0 (x200g lines 206-220):  M_S = Dm ht,  Dm = Ainv diag(1/c_b0) T Bal,
     ht = Sum_lam y^(lam eps) G_lam(y) Sum_p (log y)^p/p! Nl^p c_lam,   G_lam holomorphic, G_lam(0) = Bl[lam], G = Sum_a eps^(a+sh) g_a,
     g_a' = A^(0) g_a + Sum_(k>=1) A^(k) g_(a-k) - (lam/y) g_(a-1) - Sum_k Na_k g_(.,a-k)/y        (x200g lines 185-199)
   in Taylor coefficients g_a = Sum_n g_(a,n) y^n  (A^(k) = Sum_(m>=-1) A^(k)_m y^m):
     (n - A^(0)_-1) g_(a,n) = Sum_(m=0..n-1) A^(0)_m g_(a,n-1-m) + Sum_(k>=1) Sum_(m>=-1) A^(k)_m g_(a-k,n-1-m) - lam g_(a-1,n) - Sum_k Na_k g_(.,a-k,n);
   n = 0 is the holomorphy condition (printed as a residual).  With w = K_key . Dm = Sum_q w_q y^q:
     coefficient of y^(t + lam eps) (log y)^p/p!  =  Sum_(q+n=t) w_q . G_n Nl^p c_lam,   t = -1 (residue), t = -2, -3 (must vanish).
   Exactness as x200g: through eps^(kmax + sh - P), P = eps pole order of the w_q used (and capped by the truncation of w).
   Output Kfam/<fam><suf>_thr239.m = <|"lams", "kmin", "kmax", "shift", "res" -> <|key -> <|{lam, p, t} -> <|"exactTo", "ser"|>|>|>|>.
   usage: x239_thr.wls <fam> <suf> *)
$HistoryLength = 0; $MaxExtraPrecision = 4000; t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; suf = args[[2]];
kf[x_] := odir <> "Kfam/" <> fam <> suf <> x;
gfr = Get[kf["_gframe.m"]]; If[gfr["pole0"] > 1, Print["frame not Fuchsian at s23 = 0"]; Exit[2]];
M = gfr["M"]; T = gfr["T"]; S = gfr["S"]; n = Length[M]; gfr = None;
b0 = Get[kf["_b0.m"]]; cb = b0["c"][[S]]; dsc = Get[kf["_disc.m"]];
cf = Get[kf["_c166q.m"]]; lams = cf["lams"]; Bl = cf["Bl"]; kmin = cf["kmin"]; Bal = cf["Bal"] /. y -> s23; JlE = cf["JlE"];
cvals = Block[{$MaxExtraPrecision = 60}, cf["c"] /. Dispatch[Normal[cf["G1"]]] /. Dispatch[Normal[cf["IW"]]] /. Dispatch[Normal[cf["IWB"]]]];   (* x239d *) If[KeyExistsQ[cf, "kmaxc"], cvals = Take[cvals, cf["kmaxc"] - kmin + 1]];
sh = Lookup[cf, "shift", 0]; cf = None;
nO = Length[cvals]; kmax = kmin + nO - 1; nA = kmax - kmin; ehi = nA + 10;
nbq = suf === "_slnb"; sufK = If[nbq, "_sl", suf]; If[nbq, Ainv = Get[odir <> "Kfam/" <> fam <> "_sl_nb.m"]["Ainv"]];
dl = Length[First[Bl[#]]] & /@ lams; off = Association[Thread[lams -> Most[Prepend[Accumulate[dl], 0]]]];
idn = IdentityMatrix[n];
stamp[fam, suf, ": ", n, " masters; classes ", Thread[lams -> dl], "; c at eps^", kmin, " .. eps^", kmax, "; shift ", sh];
(* Laurent (s23) - Taylor (eps) coefficients of a rational function: list of {q, e} -> value, q <= qhi, e <= eh *)
le[x_, qhi_, eh_] := Module[{sr, out = {}},
   If[x === 0 || (FreeQ[x, s23] && qhi < 0), Return[{}]];
   sr = If[FreeQ[x, s23], SeriesData[s23, 0, {x}, 0, qhi + 1, 1], Series[x, {s23, 0, qhi}]];
   If[Head[sr] =!= SeriesData, sr = SeriesData[s23, 0, {x}, 0, qhi + 1, 1]];
   If[sr[[6]] =!= 1, Print["fractional power of s23"]; Exit[3]];
   Do[With[{cq = Together[SeriesCoefficient[sr, q]]}, If[cq =!= 0,
      With[{se = Series[cq, {eps, 0, eh}]}, If[Head[se] =!= SeriesData, AppendTo[out, {q, 0} -> cq],
        If[se[[6]] =!= 1, Print["fractional power of eps"]; Exit[3]];
        Do[With[{v = SeriesCoefficient[se, e]}, If[v =!= 0, AppendTo[out, {q, e} -> v]]], {e, se[[4]], eh}]]]]], {q, sr[[4]], qhi}];
   out];
(* the same for an array: <|{q, e} -> SparseArray|> *)
leM[X_, qhi_, eh_] := Module[{rl = <||>, pos = Most[ArrayRules[SparseArray[X]]][[All, 1]]},
   Do[Do[(rl[r[[1]]] = Append[Lookup[rl, Key[r[[1]]], {}], ps -> r[[2]]]), {r, le[Extract[X, ps], qhi, eh]}], {ps, pos}];
   Association[KeyValueMap[#1 -> SparseArray[#2, Dimensions[X]] &, rl]]];
lowQ[a_] := If[a === <||>, 0, Min[Keys[a][[All, 1]]]]; lowEa[a_] := If[a === <||>, 0, Min[Keys[a][[All, 2]]]];
(* product of two such expansions, truncated at s23^qhi and eps^eh *)
mulLE[a_, b_, qhi_, eh_] := Module[{out = <||>},
   Do[With[{q = ka[[1]] + kb[[1]], e = ka[[2]] + kb[[2]]}, If[q <= qhi && e <= eh, out[{q, e}] = Lookup[out, Key[{q, e}], 0] + a[ka] . b[kb]]],
    {ka, Keys[a]}, {kb, Keys[b]}];
   Select[out, Function[v, AnyTrue[Flatten[Normal[v]], # =!= 0 &]]]];
(* pole order at s23 = 0 of every entry, from numerator and denominator *)
ordS[pl_] := Module[{e = Expand[pl], k = 0}, If[e === 0, Return[Infinity]]; While[(e /. s23 -> 0) === 0, e = Expand[e/s23]; k++]; k];
pOrd[X_] := Max[0, Max[Map[If[# === 0, 0, With[{tg = Together[#]}, ordS[Denominator[tg]] - ordS[Numerator[tg]]]] &, Flatten[{X}]]]];
fac = If[nbq, {Ainv, DiagonalMatrix[1/cb], T, Bal}, {DiagonalMatrix[1/cb], T, Bal}];
pf = pOrd /@ fac;
stamp["pole orders at s23 = 0 of the factors of Dm: ", pf];
kfa = Get[odir <> "Kfam/" <> fam <> sufK <> ".m"]; full = kfa["Masters"]; idxS = dsc["Idx"][[S]];
If[If[nbq, Get[odir <> "Kfam/" <> fam <> "_sl_b0.m"]["Masters"], b0["Masters"]][[S]] =!= full[[idxS]], Print["master lists of the subsystem and of the amplitude file differ"]; Exit[2]];
kv = Association[KeyValueMap[#1 -> #2[[idxS]] &, kfa["K"]]]; kfa = None;
pK = Max[pOrd /@ Values[kv]];
stamp[Length[kv], " structures; pole order of K at s23 = 0: ", pK];
(* Laurent-eps expansions of the factors, each to the s23 order the others require for w_q, q <= -1 *)
facE = Table[leM[fac[[i]], -1 + pK + Total[Drop[pf, {i}]], ehi], {i, Length[fac]}];
stamp["factors of Dm expanded"];
(* Dm, accumulated from the right *)
DmE = Fold[Function[{acc, i}, mulLE[facE[[i]], acc, -1 + pK + Total[pf[[;; i - 1]]], ehi]], Last[facE], Range[Length[fac] - 1, 1, -1]];
(* exactness in eps of a truncated product: {E1, l1} x {E2, l2} -> {min(ehi, E1 + l2, E2 + l1), l1 + l2} (l = lowest order) *)
exP[{e1_, l1_}, {e2_, l2_}] := {Min[ehi, e1 + l2, e2 + l1], l1 + l2};
exDm = Fold[exP[#2, #1] &, {ehi, lowEa[Last[facE]]}, Reverse[{ehi, lowEa[#]} & /@ Most[facE]]];
facE = None;
kE = Association[KeyValueMap[#1 -> leM[#2, -1 + Total[pf], ehi] &, kv]];
wE = Association[KeyValueMap[Function[{key, k}, key -> mulLE[k, DmE, -1, ehi]], kE]];
eW = Min[exP[{ehi, lowEa[#]}, exDm][[1]] & /@ Values[kE]]; kE = None;
wE = Select[wE, # =!= <||> &];
pw = Max[Append[-lowQ /@ Values[wE], 1]];
stamp["w = K . Dm expanded; ", Length[wE], " structures with a non-zero w at s23^-1 or below; pole order of w ", pw];
(* Frobenius: Taylor coefficients of G_lam to order nmax = pw - 1 *)
nmax = pw - 1;
AE = leM[If[Bal === idn, M, Together[Inverse[Bal] . (M . Bal - D[Bal, s23])]], Max[nmax - 1, -1], nA];
If[lowQ[AE] < -1, Print["frame matrix after the balance has a pole of order > 1 at 0"]; Exit[2]];
kn = Max[0, -lowEa[AE]];
If[Min[Append[Select[Keys[AE], #[[1]] == -1 &][[All, 2]], 0]] < 0, Print["negative eps power in the residue matrix of the frame"]; Exit[2]];
If[kn > 0, Print["negative eps powers in the Taylor coefficients of the frame matrix: kn = ", kn]];
zM = SparseArray[{}, {n, n}]; zv = ConstantArray[0, n];
Aq[m_, k_] := Lookup[AE, Key[{m, k}], zM];
stamp["frame matrix expanded: Taylor depth ", nmax];
Hs = <||>; hres = 0;
Do[Module[{U0 = Bl[lam], dq, Na, g = <||>, gg, ls, Gm, Nl, cv, L0 = Aq[-1, 0]},
   gg[k_] := Lookup[g, Key[k], zv];
   dq = Length[First[U0]];
   Nl = Together[JlE[lam] - lam eps IdentityMatrix[dq]];
   Na = Table[Map[If[# === 0, 0, SeriesCoefficient[#, {eps, 0, k}]] &, Nl, {2}], {k, 0, nA}];
   Do[g[{cq, a, 0}] = Map[If[# === 0, 0, SeriesCoefficient[#, {eps, 0, a}]] &, U0[[All, cq]]], {cq, dq}, {a, 0, nA}];
   (* holomorphy residual at n = 0 *)
   Do[With[{r = Aq[-1, 0] . gg[{cq, a, 0}] + Sum[Aq[-1, k] . gg[{cq, a - k, 0}], {k, 1, a}] - If[a >= 1, lam gg[{cq, a - 1, 0}], 0] -
        Sum[Na[[k + 1, i, cq]] gg[{i, a - k, 0}], {k, 0, a}, {i, dq}]}, hres = Max[hres, Max[Abs[N[Flatten[{r}], 20]]]]], {cq, dq}, {a, 0, nA}];
   Do[ls = LinearSolve[SparseArray[nn IdentityMatrix[n]] - L0];
    Do[With[{rhs = Sum[Aq[m, k] . gg[{cq, a - k, nn - 1 - m}], {m, 0, nn - 1}, {k, -kn, a + kn (nn - 1 - m)}] +
         Sum[Aq[-1, k] . gg[{cq, a - k, nn}], {k, 1, a + kn nn}] - lam gg[{cq, a - 1, nn}] -
         Sum[Na[[k + 1, i, cq]] gg[{i, a - k, nn}], {k, 0, Min[nA, a + kn nn]}, {i, dq}]},
       g[{cq, a, nn}] = ls[Normal[rhs]]], {a, -kn nn, nA}, {cq, dq}], {nn, 1, nmax}];
   cv = Sum[eps^o cvals[[o - kmin + 1]][[off[lam] + Range[dq]]], {o, kmin, kmax}];
   Do[Gm = Transpose[Table[Sum[eps^(a + sh) gg[{cq, a, nn}], {a, -kn nn, nA}], {cq, dq}]];
    Do[Hs[{lam, p, nn}] = Map[Function[x, Sum[eps^o Coefficient[x, eps, o], {o, kmin + sh - kn nn, kmax + sh}]], Expand[Gm . (If[p == 0, IdentityMatrix[dq], MatrixPower[Nl, p]] . cv)]],
     {p, 0, dq - 1}], {nn, 0, nmax}]], {lam, lams}];
stamp["Frobenius coefficients and H = G_n Nl^p c; holomorphy residual at n = 0: ", ScientificForm[hres, 3]];
lowE[x_] := If[x === 0, Infinity, Exponent[x + eps^999, eps, Min]];
res = <||>; hiMax = 0;
Do[Module[{wk = wE[key], out = <||>},
   Do[Module[{terms, P, val, ex},
      terms = Select[Table[{q, t - q}, {q, lowQ[wk], -1}], 0 <= #[[2]] <= nmax &];
      val = Sum[Module[{wq = Sum[eps^e Lookup[wk, Key[{tq[[1]], e}], ConstantArray[0, n]], {e, lowEa[wk], eW}]},
          Expand[Normal[wq] . Hs[{lam, p, tq[[2]]}]]], {tq, terms}];
      P = Max[0, -Min[Append[Table[Min[Append[Select[Keys[wk], #[[1]] == tq[[1]] &][[All, 2]], 0]], {tq, terms}], 0]]];
      ex = Min[kmax + sh - P - kn Max[terms[[All, 2]]], eW + kmin + sh];
      If[val =!= 0 && AnyTrue[Table[Coefficient[val, eps, o], {o, lowE[val], ex}], Abs[N[#]] > 10^-20 &],
       If[t < -1, hiMax = Max[hiMax, Max[Abs[N[Table[Coefficient[val, eps, o], {o, lowE[val], ex}]]]]]];
       out[{lam, p, t}] = <|"exactTo" -> ex, "ser" -> Table[{o, Chop[Coefficient[val, eps, o], 10^-40]}, {o, lowE[val], ex}]|>]],
     {lam, lams}, {p, 0, dl[[First[FirstPosition[lams, lam]]]] - 1}, {t, -1, -Min[3, pw], -1}];
   If[out =!= <||>, res[key] = out]], {key, Keys[wE]}];
stamp["structures with a threshold term: ", Length[res], "; largest coefficient at s23^(-2+lam eps) or below (must vanish): ", ScientificForm[hiMax, 3]];
Do[Print["   ", InputForm[key], " ", InputForm[k3], " exact to eps^", res[key][k3]["exactTo"], ": ", InputForm[N[res[key][k3]["ser"], 10]]], {key, Keys[res]}, {k3, Keys[res[key]]}];
Put[<|"lams" -> lams, "kmin" -> kmin, "kmax" -> kmax, "shift" -> sh, "pw" -> pw, "holoRes" -> hres, "hiMax" -> hiMax, "res" -> res|>, kf["_thr239.m"]];
stamp["done"];
