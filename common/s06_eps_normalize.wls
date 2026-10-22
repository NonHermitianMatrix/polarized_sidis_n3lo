(* s06 step 2m: epsilon normalization of the assembled rr129 system (s06_assemble.wls, assemble_ffb.m).
   After the sector transformations, entries between sectors still have epsilon^0 parts (dlog forms) or 1/epsilon
   poles (assemble_ffb.txt). Both are fixed by M_i -> ep^k_i M_i (entry ij scales by ep^(k_i - k_j)):
   (1) lowest ep-power ord_ij of every entry; integers k_i with k_i - k_j + ord_ij >= 1 (FindInstance);
   (2) remaining pure-ep factors removed by Libra FactorDependence (constant in s, t, w) on sampled matrices
       (Libra Tutorial1 Example 5), at rational points from the RationalizeRoots parametrization where sqrt(P) is rational;
   Gates: A vanishes at ep = 0; A/ep independent of ep; integrability. Output: eps_normalize_ffb.m (S with A = ep S). *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result"; vars = {s, t, w};
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
asm = Get[FileNameJoin[{out, "assemble_ffb.m"}]]; An = asm["A"]; n = Length[An[[1]]];
lo[e_] := If[e === 0, Infinity, With[{x = Together[e]}, Exponent[Numerator[x], ep, Min] - Exponent[Denominator[x], ep, Min]]];
ord = Table[Min[lo /@ An[[All, i, j]]], {i, n}, {j, n}];
pr["TOOL lowest ep power over entries: ", Min[Select[Flatten[ord], NumberQ]], "; entries with order <= 0: ", Count[Flatten[ord], _?(NumberQ[#] && # <= 0 &)]];
cons = Flatten@Table[If[ord[[i, j]] =!= Infinity, kk[i] - kk[j] + ord[[i, j]] >= 1, Nothing], {i, n}, {j, n}];
sol = FindInstance[Join[cons, Table[-6 <= kk[i] <= 6, {i, n}]], Table[kk[i], {i, n}], Integers];
If[sol === {},
  pr["TOOL no integer ep-normalization exists; entries of order <= 0 by row/column:"];
  Do[If[NumberQ[ord[[i, j]]] && ord[[i, j]] <= 0, pr["  [", i, ",", j, "] order ", ord[[i, j]]]], {i, n}, {j, n}];
  gate["integer_eps_normalization", False]; Put[<|"ord" -> ord, "gates" -> gates|>, FileNameJoin[{out, "eps_normalize_ffb.m"}]]; Exit[]];
kvec = Table[kk[i], {i, n}] /. First[sol]; pr["TOOL ep exponents k_i: ", kvec];
A1 = Table[Map[Together, Table[ep^(kvec[[i]] - kvec[[j]]) An[[v, i, j]], {i, n}, {j, n}], {2}], {v, 3}];
gate["vanishes_at_ep0", AllTrue[Flatten[A1 /. ep -> 0], # === 0 &]];
(* constant (kinematics-independent) eps transformation so that A/ep is ep-independent *)
par = First[Get[FileNameJoin[{out, "roots.m"}]]["parametrizations"][[1, 2]]] /. t[i_Integer] :> Symbol["y" <> ToString[i]];
ypts = {{7/5, 3/11, 2/9}, {5/3, -4/7, 3/13}, {9/7, 2/5, -5/11}};
kin = Function[yy, Thread[vars -> (vars /. par /. Thread[{y1, y2, y3} -> yy])]] /@ ypts;
pr["TOOL sample points (s,t,w): ", InputForm[vars /. kin], "; sqrt(P) rational there: ", AllTrue[kin, Function[k, Head[Sqrt[(1 - w)^2 - 4 s t] /. k] =!= Power]]];
samples = Flatten[Table[Map[Together, A1[[v]] /. k, {2}], {k, kin}, {v, 3}], 1];
Tc = Quiet[FactorDependence[samples/ep, ep, 1] /. _C -> 1];
pr["TOOL FactorDependence transformation found: ", MatrixQ[Tc] && Quiet[Det[Tc]] =!= 0, "; depends only on ep: ", FreeQ[Tc, s | t | w]];
If[MatrixQ[Tc] && Quiet[Det[Tc]] =!= 0,
  Tci = Map[Together, Inverse[Tc], {2}]; A2 = Table[Map[Together, Tci . A1[[v]] . Tc, {2}], {v, 3}], A2 = A1];
Sm = Map[Together, A2/ep, {3}];
gate["A_over_ep_eps_independent", FreeQ[Sm, ep]];
pt = {s -> 3/7, t -> -5/11, w -> 2/13, ep -> 3/101};
gate["integrability", And @@ Flatten@Table[Together[(D[A2[[a]], vars[[b]]] /. pt) - (D[A2[[b]], vars[[a]]] /. pt) + (A2[[a]] /. pt) . (A2[[b]] /. pt) - (A2[[b]] /. pt) . (A2[[a]] /. pt)] === ConstantArray[0, {n, n}], {a, 3}, {b, a + 1, 3}]];
Put[<|"k" -> kvec, "Tconst" -> If[MatrixQ[Tc], Tc, None], "S" -> Sm, "A" -> A2, "gates" -> gates|>, FileNameJoin[{out, "eps_normalize_ffb.m"}]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE eps normalize"];
