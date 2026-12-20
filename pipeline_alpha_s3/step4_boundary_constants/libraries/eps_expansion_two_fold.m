(* eps_expansion_two_fold.m (2026-12-06; notes item 168): eps-expansion of two-fold region integrals (two denominator linear forms), needs eps_expansion_one_fold.m.
     I = Int_0^1 du u^a1 (1-u)^b1 Ru(u)  Int_0^1 dt t^a2 (1-t)^(b2 + be2 eps) Rt(u,t) Prod_k (1 - t/tau_k(u))^(h_k eps),
   a1, b1, a2, b2 >= 0 integers; tau_k(u) Moebius, outside [0,1] for u in [0,1].  Inner variable x (= t), outer symbol uu.
   (1) inner: eulerSeries with uu symbolic -> words in {0, 1, tau_k(uu)} at 1 (shuffle-regularized by regG), coefficients rational in uu;
   (2) fibration in uu (base point 0): dG(a_1..a_n; 1) = Sum_i G(..^a_i..; 1) dlog[(a_(i-1) - a_i)/(a_(i+1) - a_i)], a_0 = 1, a_(n+1) = 0,
       identically vanishing differences dropped, reduced words regularized (G(0;1) = G(1;1) = 0 is consistent with the formula);
       boundary G(a(0); 1) (symbol G1c), zero if a letter is infinite at 0; a non-constant letter reaching 0 or 1 at uu = 0 is refused;
   (3) outer: Int_0^1 rho(u) G(v; u) by intW (partial fractions, parts), as the remainder of eulerSeries.
   Letters inside (0,1) can appear (letter collisions); they cancel in the total; numbers on one common complex contour (gplNumC). *)
canonL[l_] := If[FreeQ[l, uu], If[NumericQ[l], RootReduce[l], l], With[{t = Together[l]}, With[{nu = Numerator[t], de = Denominator[t]},
     With[{lc = Coefficient[de, uu, Exponent[de, uu]]}, Expand[nu/lc]/Expand[de/lc]]]]];   (* denominator monic in uu *)
at0[l_] := If[FreeQ[l, uu], l, With[{t = Together[l]}, If[(Denominator[t] /. uu -> 0) === 0, Infinity, canonL[t /. uu -> 0]]]];
rootsM[p_, sg_] := If[FreeQ[p, uu], {}, Flatten[Table[If[FreeQ[f[[1]], uu], {},
      Map[{canonL[#], sg f[[2]]} &, uu /. Solve[f[[1]] == 0, uu]]], {f, FactorList[p]}], 1]];
dlogR[f_] := With[{t = Together[f]}, Join[rootsM[Numerator[t], 1], rootsM[Denominator[t], -1]]];
fibG[w_List] := fibG[w] = Module[{n = Length[w], aa, res, w0},
   Which[n == 0, Return[<|{} -> 1|>, Module], FreeQ[w, uu], Return[<|{} -> G1c[w]|>, Module]];
   aa = Join[{1}, w, {0}]; w0 = at0 /@ w;
   If[AnyTrue[Range[n], ! FreeQ[w[[#]], uu] && MemberQ[{0, 1}, w0[[#]]] &], Throw["fibration: letter reaches 0 or 1 at u = 0"]];
   res = <|{} -> If[MemberQ[w0, Infinity], 0, G1c[w0]]|>;
   Do[With[{num = Together[aa[[i]] - aa[[i + 1]]], den = Together[aa[[i + 2]] - aa[[i + 1]]]},
     With[{f = Together[If[num === 0, 1, num]/If[den === 0, 1, den]]},
      If[! FreeQ[f, uu], With[{rr = dlogR[f], sub = regG[Delete[w, i]]},
         res = Merge[Join[{res}, Flatten[Table[KeyValueMap[Function[{v, cv}, KeyMap[Prepend[#, r[[1]]] &, (r[[2]] cv) # & /@ fibG[v]]], sub], {r, rr}]]], Total]]]]],
    {i, n}];
   Select[res, # =!= 0 &]];
(* inner words (letters in uu) with coefficients (rational in uu) -> u-words with coefficients *)
toU[a_Association] := Merge[Join[{<||>}, KeyValueMap[Function[{w, c}, Merge[Join[{<||>}, KeyValueMap[Function[{v, cv}, (c cv) # & /@ fibG[v]], regG[w]]], Total]], a]], Total];
(* the two-fold series: list over orders 0..K of Association word -> coefficient (numbers, G1c[...] boundary constants) *)
twoFoldSeries[{a1_Integer, b1_Integer, Ru_}, {a2_Integer, b2_Integer, be2_, Rt_, facsT_List}, K_Integer] := Module[{inn, U},
   If[Min[a1, b1, a2, b2] < 0, Throw["twoFold: negative endpoint power"]];
   inn = eulerSeries[a2, 0, b2, be2, Rt, facsT, K];                       (* orders -2..K, position k+3 *)
   inn = Table[Merge[KeyValueMap[(canonL /@ #1) -> #2 &, inn[[k + 3]]], Total], {k, 0, K}];
   U = Table[gclean[toU[inn[[k + 1]]]], {k, 0, K}];
   If[! AllTrue[Flatten[Table[FactorList[Denominator[Together[Ru c]]][[All, 1]], {u0, U}, {c, Values[u0]}]], Exponent[# /. uu -> x, x] <= 1 &],
    Throw["twoFold: non-linear denominator in the outer variable"]];
   Table[gclean[Merge[Join[{<||>}, KeyValueMap[Function[{v, c}, intW[x^a1 (1 - x)^b1 (Ru /. uu -> x) (c /. uu -> x), v]], U[[k + 1]]]], Total]], {k, 0, K}]];
(* numbers: convergent words at 1 (regG), word ODE on the contour t = s + i kap s (1 - s) *)
gplNumC[words_List] := Module[{allw, L, idx, lets, lk, rk, kap, rhsF, vend, need},
   need = DeleteCases[Union[words], {}];
   If[need === {}, Return[<||>]];
   allw = Union[Flatten[Table[Drop[w, j], {w, need}, {j, 0, Length[w] - 1}], 1]]; L = Length[allw]; idx = Association[Thread[allw -> Range[L]]];
   lets = Union[First /@ allw]; lk = Table[First[Flatten[Position[lets, First[w], {1}, Heads -> False]]], {w, allw}]; lets = N[lets, 40];
   rk = Table[If[Length[w] == 1, 0, idx[Rest[w]]], {w, allw}];
   kap = Min[1/4, Min[Append[Abs[Im[Select[lets, 0 < Re[#] < 1 && Im[#] != 0 &]]]/2, 1]]];
   With[{letV = lets[[lk]], rkP = rk + 1},     (* vectorized right-hand side *)
    rhsF[s_?NumericQ, vv_?VectorQ] := With[{t = s + I kap s (1 - s), dt = 1 + I kap (1 - 2 s)}, dt Prepend[vv, 1][[rkP]]/(t - letV)]];
   vend = NDSolveValue[{vv'[s] == rhsF[s, vv[s]], vv[10^-30] == ConstantArray[0, L]}, vv[1 - 10^-22], {s, 10^-30, 1 - 10^-22},
     WorkingPrecision -> 32, PrecisionGoal -> 20, AccuracyGoal -> 24, MaxSteps -> 10^6, Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   Association[Table[need[[j]] -> vend[[idx[need[[j]]]]], {j, Length[need]}]]];
(* value of an expression in G1[w], G1c[w] (words possibly divergent: regularized first) *)
gValue[ex_] := Module[{gs = Union[Cases[{ex}, (G1 | G1c)[_], Infinity]], reg, conv, vals},
   reg = Association[Table[g -> gclean[regG[g[[1]]]], {g, gs}]];
   conv = Union[Flatten[Keys /@ Values[reg], 1]];
   vals = gplNumC[conv];
   N[ex /. Table[g -> Total[KeyValueMap[#2 If[#1 === {}, 1, vals[#1]] &, reg[g]]], {g, gs}], 20]];
