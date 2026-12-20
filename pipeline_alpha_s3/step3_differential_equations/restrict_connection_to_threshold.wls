(* x169_restrict (2026-12-10, notes items 205, 208): the connection restricted to the threshold s23 = 0, for one exponent class.
   Input: Kfam/<fam>_ds23_s3.m, _dt_s3.m (x168: d/ds23 M = Bs M, d/dt M = Bt M at s = 3, s23 and t symbolic), subsystem Idx of _sl_b0.m.
   At eps = e0 and t = t0 (rational numbers): solutions M = s23^(lam e0) Sum_{n >= n0} s23^n v_n of the s23 equation, as the null space of the
   banded system  (m + lam e0) v_m = Sum_k A_k v_{m-1-k}  (A_k Laurent coefficients of Bs), truncated at n0 + W; rows reduced, pivots in the
   lowest orders, so U_i has 1 at pivot i and 0 at the other pivots.  The physical vector is M = Sum c_i(t) U_i, c_i = coefficient of the pivot
   (master, power), and flatness gives  d/dt c = C c,  C_ji = (Bt U_i) at pivot j.
   Checks: flatness of (Bs, Bt) at a rational point (option chk); (Bt U_i) vanishes below the order n0.
   usage: x169_restrict.wls <fam> <lam> <e0> <n0> <W> "t1,t2,..." <tag> [chk] [piv=<file>]  ->  Kfam/<fam>_C169_<tag>.txt, _C169_<tag>_piv.m *)
$HistoryLength = 0; t0a = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0a], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; lam = ToExpression[args[[2]]]; e0 = ToExpression[args[[3]]];
n0 = ToExpression[args[[4]]]; W = ToExpression[args[[5]]]; tl = ToExpression["{" <> args[[6]] <> "}"]; tag = args[[7]];
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
(* x169e: the subsystem is keyed by the masters of _sl_b0.m, located in the master list of the x168 reduction (Idx counts in the list of the slice reduction, which need not be the same list) *)
set = With[{b0m = Get[odir <> "Kfam/" <> fam <> "_sl_b0.m"]["Masters"], mF = Get[odir <> "Kfam/" <> fam <> "_ds23_s3.m"]["Masters"]},
   With[{pos = Flatten[Position[mF, #, {1}, Heads -> False]] & /@ b0m},
    Print["b0 masters ", Length[b0m], "; absent from the x168 master list: ", InputForm[Pick[b0m, pos, {}]], "; Idx agrees: ", Sort[Flatten[pos]] === Sort[Get[odir <> "Kfam/" <> fam <> "_sl_b0.m"]["Idx"]]];
    Sort[Flatten[pos]]]];
BsF = Get[odir <> "Kfam/" <> fam <> "_ds23_s3.m"]["B"]; BtF = Get[odir <> "Kfam/" <> fam <> "_dt_s3.m"]["B"]; nF = Length[BsF]; If[MemberQ[args, "full"] || ! AllTrue[Flatten[BsF[[set, Complement[Range[nF], set]]]], # === 0 &], set = Range[nF]]; comp = Complement[Range[nF], set];   (* x169b: option full = all masters *)
stamp[fam, ": subsystem ", Length[set], " of ", nF, " masters; closed under d/ds23: ", AllTrue[Flatten[BsF[[set, comp]]], # === 0 &],
  ", under d/dt: ", AllTrue[Flatten[BtF[[set, comp]]], # === 0 &]];
BsE = BsF[[set, set]]; BtE = BtF[[set, set]]; n = Length[set]; Clear[BsF, BtF];
If[MemberQ[args, "chk"], Module[{pt = {s23 -> 3/11, t -> -5/13, eps -> 2/7}, dBs, dBt, bs, bt, Z},
   dBs = Map[If[# === 0, 0, D[#, t] /. pt] &, BsE, {2}]; dBt = Map[If[# === 0, 0, D[#, s23] /. pt] &, BtE, {2}]; bs = BsE /. pt; bt = BtE /. pt;
   Z = dBs - dBt + bs . bt - bt . bs;
   stamp["flatness d_t Bs - d_s Bt + [Bs, Bt] at ", pt, ": max |entry| = ", Max[Abs[Flatten[Z]]]]]];
Bs = BsE /. eps -> e0; Bt = BtE /. eps -> e0; Clear[BsE, BtE];
nzS = Position[Bs, x_ /; x =!= 0, {2}, Heads -> False]; nzT = Position[Bt, x_ /; x =!= 0, {2}, Heads -> False];
(* Laurent coefficients {order, value} of a rational function of s23 with rational coefficients, orders <= hi *)
lau[e_, hi_] := If[e === 0, {}, Module[{tg = Together[e], nu, de, p, cl},
    nu = Numerator[tg]; de = Denominator[tg]; p = Exponent[de, s23, Min];
    If[hi + p < 0, Return[{}, Module]];
    cl = CoefficientList[Normal[Series[nu/Cancel[de/s23^p], {s23, 0, hi + p}]] + s23^(hi + p + 1), s23];
    DeleteCases[Table[{k - p, cl[[k + 1]]}, {k, 0, hi + p}], {_, 0}]]];
out = odir <> "Kfam/" <> fam <> "_C169_" <> tag; pivF = SelectFirst[args, StringStartsQ[#, "piv="] &, None];
piv = If[pivF === None, None, Get[odir <> "Kfam/" <> StringDrop[pivF, 4]]["piv"]];   (* x169c: the file holds an association *)
str = OpenWrite[out <> ".txt"];
Do[Module[{tb = AbsoluteTime[], lS, lT, pS, pT, NN = n0 + W, Nlow, mlo, rules, M0, ns, rr, pc, tru, U, uu, BtU, Cm, below, nb = W + 1},
   lS = Map[{#, lau[Bs[[#[[1]], #[[2]]]] /. t -> tv, W]} &, nzS]; lT = Map[{#, lau[Bt[[#[[1]], #[[2]]]] /. t -> tv, W]} &, nzT];
   pS = -Min[Flatten[lS[[All, 2, All, 1]]]]; pT = -Min[Flatten[lT[[All, 2, All, 1]]]]; Nlow = NN - pS - 1; mlo = n0 + 1 - pS;
   (* row block r <-> m = mlo + r - 1, column block c <-> j = n0 + c - 1 *)
   rules = Flatten[Table[With[{a = e[[1, 1]], b = e[[1, 2]]}, Table[With[{k = kv[[1]], val = kv[[2]]},
        Table[With[{j = m - 1 - k}, If[n0 <= j <= NN, {(m - mlo) n + a, (j - n0) n + b} -> -val, Nothing]], {m, mlo, mlo + nb - 1}]], {kv, e[[2]]}]], {e, lS}]];
   M0 = SparseArray[rules, {nb n, nb n}] + SparseArray[Flatten[Table[If[n0 <= m <= NN, Table[{(m - mlo) n + a, (m - n0) n + a} -> m + lam e0, {a, n}], Nothing],
        {m, mlo, mlo + nb - 1}]], {nb n, nb n}];
   ns = NullSpace[M0];
   If[ns === {}, stamp["t = ", tv, ": empty null space"]; Continue[]];
   rr = RowReduce[ns]; pc = Flatten[FirstPosition[#, x_ /; x =!= 0, {0}, {1}, Heads -> False] & /@ rr];
   tru = Flatten[Position[pc, x_ /; 1 <= x <= (Nlow - n0 + 1) n, {1}, Heads -> False]];
   If[piv === None, piv = pc[[tru]]; Put[<|"piv" -> piv, "labels" -> ({n0 + Quotient[# - 1, n], set[[Mod[# - 1, n] + 1]]} & /@ piv), "n0" -> n0, "W" -> W, "lam" -> lam, "e0" -> e0|>, out <> "_piv.m"]];
   If[Length[tru] =!= Length[piv] || MatrixRank[rr[[tru]][[All, piv]]] < Length[piv],
     stamp["t = ", tv, ": pivot set does not fit (true solutions ", Length[tru], ", pivots ", Length[piv], ")"]; Continue[]];
   U = Inverse[rr[[tru]][[All, piv]]] . rr[[tru]];
   uu[i_, j_] := If[n0 <= j <= NN, U[[i, (j - n0) n + 1 ;; (j - n0 + 1) n]], ConstantArray[0, n]];
   (* (Bt U_i) at order m, component a *)
   BtU[i_, m_] := Module[{v = ConstantArray[0, n]}, Do[With[{a = e[[1, 1]], b = e[[1, 2]]}, Do[v[[a]] += kv[[2]] uu[i, m - kv[[1]]][[b]], {kv, e[[2]]}]], {e, lT}]; v];
   Cm = Table[With[{m = n0 + Quotient[piv[[j]] - 1, n], a = Mod[piv[[j]] - 1, n] + 1}, BtU[i, m][[a]]], {j, Length[piv]}, {i, Length[piv]}];
   below = Max[Abs[Flatten[Table[BtU[i, m], {i, Length[piv]}, {m, n0 - pT, n0 - 1}]]]];
   WriteString[str, ToString[InputForm[{tv, Cm}], PageWidth -> Infinity], "\n"];
   stamp["t = ", tv, ": pole orders (Bs, Bt) ", {pS, pT}, "; null space ", Length[ns], ", true ", Length[tru], "; pivots (order, master) ",
     {n0 + Quotient[# - 1, n], set[[Mod[# - 1, n] + 1]]} & /@ piv, "; max |Bt U| below n0: ", below, "; ", Round[AbsoluteTime[] - tb], " s"];
   If[tv === First[tl], Print["C = ", InputForm[Cm]]];
   (* x169d, option lp: for every master of the subsystem the lowest order with a non-zero component and its coefficients on the U_i *)
   If[MemberQ[args, "lp"], With[{ol = OpenWrite[out <> "_lp_" <> StringReplace[ToString[InputForm[tv]], "/" -> "o"] <> ".txt"]},
     Do[With[{nl = SelectFirst[Range[n0, Nlow], Function[j, AnyTrue[Table[uu[i, j][[a]], {i, Length[piv]}], # =!= 0 &]], None]},
       If[nl =!= None, WriteString[ol, ToString[InputForm[{set[[a]], nl, Table[uu[i, nl][[a]], {i, Length[piv]}], If[nl + 1 <= Nlow, Table[uu[i, nl + 1][[a]], {i, Length[piv]}], {}]}], PageWidth -> Infinity], "\n"]]], {a, n}];
     Close[ol]]]], {tv, tl}];
Close[str]; stamp["done"];
