(* x200_transport (2026-12-14, notes item 238): step 5, the transport of item 231(e) for a family with a general frame.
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
cf = Get[kf["_c166q.m"]]; lams = cf["lams"]; Bl = cf["Bl"]; kmin = cf["kmin"]; Bal = cf["Bal"] /. y -> s23;
If[! AllTrue[lams, AllTrue[Flatten[cf["JlE"][#] - # eps IdentityMatrix[Length[cf["JlE"][#]]]], # === 0 &] &],
  Print["residue not semisimple (Jordan blocks): logarithmic classes not implemented here"]; Exit[3]];
g1hp = {};
If[pg > 0, Get[odir <> "gpl_intc.m"]; Get[odir <> "gpl2.m"];
  gplNumHP[words_List] := Module[{need, allw, L, idx, lets, lk, rk, kap, rhsF, vend},
    need = DeleteCases[Union[words], {}]; If[need === {}, Return[<||>]];
    allw = Union[Flatten[Table[Drop[w, j], {w, need}, {j, 0, Length[w] - 1}], 1]]; L = Length[allw]; idx = Association[Thread[allw -> Range[L]]];
    lets = Union[First /@ allw]; lk = Table[First[Flatten[Position[lets, First[w], {1}, Heads -> False]]], {w, allw}]; lets = N[lets, pg + 30];
    rk = Table[If[Length[w] == 1, 0, idx[Rest[w]]], {w, allw}];
    kap = Min[1/4, Min[Append[Abs[Im[Select[lets, 0 < Re[#] < 1 && Im[#] != 0 &]]]/2, 1]]];
    With[{letV = lets[[lk]], rkP = rk + 1},
     rhsF[s_?NumericQ, vv_?VectorQ] := With[{t = s + I kap s (1 - s), dt = 1 + I kap (1 - 2 s)}, dt Prepend[vv, 1][[rkP]]/(t - letV)]];
    vend = NDSolveValue[{vv'[s] == rhsF[s, vv[s]], vv[10^-(pg + 12)] == ConstantArray[0, L]}, vv[1 - 10^-(pg + 8)], {s, 10^-(pg + 12), 1 - 10^-(pg + 8)},
      WorkingPrecision -> pg + 15, PrecisionGoal -> pg, AccuracyGoal -> pg + 4, MaxSteps -> 10^7, Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
    Association[Table[need[[j]] -> vend[[idx[need[[j]]]]], {j, Length[need]}]]];
  Module[{g1s = Union[Cases[cf["c"], G1[_], Infinity]], hjs, reg, vals},
   hjs = Select[g1s, ! FreeQ[#, "HJ"] &]; g1s = Complement[g1s, hjs];
   reg = Association[Table[g -> gclean[regG[g[[1]]]], {g, g1s}]];
   vals = gplNumHP[Union[Flatten[Keys /@ Values[reg], 1]]];
   g1hp = Normal[Association[Table[g -> Chop[Total[KeyValueMap[#2 If[#1 === {}, 1, vals[#1]] &, reg[g]]], 10^-(pg - 5)], {g, g1s}]]];
   stamp["words re-evaluated at precision goal ", pg, ": ", Length[g1s], " (", Length[hjs], " transport coefficients kept); max change against the stored values ",
    ScientificForm[Max[Append[Abs[N[(g1s /. g1hp) - (g1s /. cf["G1"]), 30]], 0]], 3]]]];
cvals = cf["c"] /. g1hp /. cf["G1"] /. cf["IW"] /. cf["IWB"]; nO = Length[cvals]; kmax = kmin + nO - 1;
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
okDiag = AllTrue[Range[n], Together[Lookup[Aser, Key[{#, #}], {0}][[1]] + chi[[#]] D[Rc[[#]], s23]/(2 Rc[[#]])] === 0 &];
If[! okDiag, Print["eps^0 diagonal is not the twist -1/2 dlog Rc: block with an eps^0 part (flag or period block), not implemented here"]; Exit[3]];
e0 = Select[nz, #[[1]] =!= #[[2]] && Aser[#][[1]] =!= 0 &];
gr = Graph[Range[n], DirectedEdge[#[[2]], #[[1]]] & /@ e0];
If[! AcyclicGraphQ[gr], Print["eps^0 off-diagonal part is cyclic: not implemented here"]; Exit[3]];
ord = TopologicalSort[gr];
stamp["eps^0 part: twist on ", Total[chi], " components, ", Length[e0], " acyclic couplings"];
If[AnyTrue[Select[Range[n], chi[[#]] == 1 &], Function[i, (Rc[[i]] /. s23 -> 0) == 0 ||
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
transport[nn_] := Module[{ch = cheb[nn], yv, AN, phi, out = <||>},
   yv = ch["y"];
   AN = Association[KeyValueMap[#1 -> Table[If[#2[[k]] === 0, 0, N[#2[[k]] /. s23 -> yv, wp]], {k, nO + 1}] &, Aser]];
   phi = Table[If[chi[[i]] == 1, Sqrt[N[(Rc[[i]] /. s23 -> yv)/(Rc[[i]] /. s23 -> 0), wp]], ConstantArray[1, nn]], {i, n}];
   Do[Module[{U0 = Bl[lam], cl, g0, gn = <||>, src, F, gi, res0 = 0},
      cl = Table[cvals[[k]][[off[lam] + Range[Length[First[U0]]]]], {k, nO}];
      g0 = Table[N[Sum[Map[SeriesCoefficient[#, {eps, 0, a}] &, U0, {2}] . cl[[nn0 - a - kmin + 1]], {a, 0, nn0 - kmin}], wp], {nn0, kmin, kmax}];
      Do[Module[{g = ConstantArray[0, {n, nn}], gprev = If[ord0 == kmin, ConstantArray[0, {n, nn}], gn[ord0 - 1]]},
         src = -lam (# / yv) & /@ gprev;
         Do[If[ord0 - k >= kmin, KeyValueMap[Function[{ij, vs}, If[vs[[k + 1]] =!= 0,
               src[[ij[[1]]]] += vs[[k + 1]] gn[ord0 - k][[ij[[2]]]]]], AN]], {k, 1, ord0 - kmin}];
         Do[F = src[[i]];
          Do[If[ij[[1]] == i, F += AN[ij][[1]] g[[ij[[2]]]]], {ij, e0}];
          res0 = Max[res0, Abs[(yv[[-1]] F[[-1]] yv[[-2]] - yv[[-2]] F[[-2]] yv[[-1]])/(yv[[-2]] - yv[[-1]])]/Max[1, Max[Abs[yv F]]]];   (* residue of F at 0 by extrapolation of y F, relative *)
          g[[i]] = (g0[[ord0 - kmin + 1, i]] + ch["Q"] . (phi[[i]] F))/phi[[i]], {i, ord}];
         gn[ord0] = g], {ord0, kmin, kmax}];
      out[lam] = <|"vals" -> Table[ye -> Table[ch["ev"][2 ye/ymax - 1] . # & /@ gn[o], {o, kmin, kmax}], {ye, ys}], "res0" -> res0|>], {lam, lams}];
   out];
r1 = transport[nN]; stamp["transport at ", nN, " nodes"];
r2 = transport[Round[3 nN/4]]; stamp["transport at ", Round[3 nN/4], " nodes"];
Do[stamp["class ", lam, ": residue of the integrands at 0 (relative) ", ScientificForm[r1[lam]["res0"], 3], "; node-number difference per order at y = ", ymax, ": ",
   ScientificForm[Max[Abs[#]], 3] & /@ ((ymax /. r1[lam]["vals"]) - (ymax /. r2[lam]["vals"]))], {lam, lams}];
(* assembly: ht(y_e) = Bal Sum_lam y_e^(lam eps) g_lam,  M_S = diag(1/c_b0) T ht;  omega = K . Disc M *)
kfa = Get[odir <> "Kfam/" <> fam <> suf <> ".m"]; full = kfa["Masters"]; idxS = dsc["Idx"][[S]];
If[b0["Masters"][[S]] =!= full[[idxS]], Print["master lists of the subsystem and of the amplitude file differ"]; Exit[2]];
lowE[x_] := If[x === 0, Infinity, Exponent[Normal[Series[x, {eps, 0, 0}]] + eps^99, eps, Min]];
res = <||>;
Do[Module[{Dm, pT, ht, fv, fser, fvS, om},
   Dm = Together[DiagonalMatrix[1/cb] . (T /. s23 -> ye) . (Bal /. s23 -> ye)];
   pT = Max[0, -Min[lowE /@ Flatten[Dm]]];
   ht = Sum[Exp[lam eps Log[ye]] Sum[eps^o ((ye /. r1[lam]["vals"])[[o - kmin + 1]]), {o, kmin, kmax}], {lam, lams}];
   fv = Dm . ht;
   fser = Table[With[{sr = Normal[Series[fv[[i]], {eps, 0, kmax - pT}]]}, Table[Coefficient[sr, eps, o], {o, kmin - pT, kmax - pT}]], {i, n}];
   fvS = Table[Sum[eps^o fser[[i, o - (kmin - pT) + 1]], {o, kmin - pT, kmax - pT}], {i, n}];
   (* omega = K . f as a product of truncated Laurent series: K to eps^(kmax - kmin - p), f from eps^(kmin - pT) to eps^(kmax - pT) *)
   om = Association[KeyValueMap[Function[{key, kv}, Module[{kk = Together[kv[[idxS]] /. s23 -> ye], p, kS, sr},
        p = Max[0, -Min[lowE /@ kk]];
        kS = Map[If[# === 0, 0, Normal[Series[#, {eps, 0, kmax - kmin - p}]]] &, kk];
        sr = Expand[kS . fvS];
        key -> <|"exactTo" -> kmax - pT - p, "ser" -> Table[{o, Chop[Coefficient[sr, eps, o], 10^-(wp - 15)]}, {o, kmin - pT - p, kmax - pT - p}]|>]], kfa["K"]]];
   res[ye] = <|"pT" -> pT, "f" -> fser, "omega" -> om|>;
   stamp["y = ", ye, ": eps poles of diag(1/c) T Bal ", pT, "; masters exact to eps^", kmax - pT, "; ", Length[om], " structures, exact to eps^",
    MinMax[Values[om][[All, "exactTo"]]]]], {ye, ys}];
Put[<|"ys" -> ys, "nodes" -> nN, "digits" -> wp, "lams" -> lams, "kmin" -> kmin, "kmax" -> kmax, "g" -> Association[Table[lam -> r1[lam]["vals"], {lam, lams}]],
   "res" -> res|>, kf["_tr200.m"]];
stamp["done"];
