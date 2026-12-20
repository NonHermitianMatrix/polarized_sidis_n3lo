(* soft_kite_function_J2.wls (2026-12-08, notes item 200): eps-expansion of the soft-kite function of type N4 (aq = {1,1}),
     J2(eps) = Int_0^1 du u^eps (1-u)^(3 eps) Phi(u)^2,   Phi(u) = Int_u^1 dt (t (1-t))^(-1-eps) = Bc - u^-eps h(u),  Bc = B(-eps,-eps),
     h(u) = Int_0^1 ds s^(-1-eps) (1 - u s)^(-1-eps) = Sum_k eps^k h_k(u):  h' = eps h/u + (1-u)^(-1-eps)/u,  h(0) = -1/eps, so
     h_-1 = -1,  h_0 = -G(1;u),  h_k = G(0, h_(k-1)) + (-1)^k [G(0,1^k;u) - G(1^(k+1);u)].
   J2 = Bc^2 Beta(1+eps,1+3eps) - 2 Bc T1 + T2,  T1 = Int (1-u)^(3eps) h,  T2 = Int u^-eps (1-u)^(3eps) h^2  (integrands without endpoint
   poles: expanded under the integral).  Words at 1 (letters 0, 1, shuffle-regularized) by the word ODE in log variables, 70 digits.
   Checks: series against the direct J2 at eps = -1/20, -1/50; J2 against the three-fold (xi1, xi2, t) integral at eps = -3/10.
   Output allch_e/n4_J2.m <|"NJ" -> NJ, "c" -> {{k, c_k}, ...}|> (J2 = Sum c_k eps^k, k = -2..NJ) and allch_e/n4_J2_words.m. *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
Get[odir <> "eps_expansion_one_fold_endpoints.m"];
NJ = 8; KH = NJ + 1;
ones[n_] := ConstantArray[1, n]; zeros[n_] := ConstantArray[0, n];
h = <|-1 -> <|{} -> -1|>, 0 -> <|{1} -> -1|>|>;
Do[h[k] = gclean[Merge[{KeyMap[Prepend[#, 0] &, h[k - 1]], <|Join[{0}, ones[k]] -> (-1)^k|>, <|ones[k + 1] -> -(-1)^k|>}, Total]], {k, 1, KH}];
sMul[a_Association, b_Association, kmax_] := Module[{la = Min[Keys[a]], lb = Min[Keys[b]]},
   Association[Table[k -> gclean[Merge[Join[{<||>}, Flatten[Table[If[KeyExistsQ[a, i] && KeyExistsQ[b, k - i], {gmul[a[i], b[k - i]]}, {}],
          {i, la, k - lb}], 1]], Total]], {k, la + lb, kmax}]]];
E3 = Association[Table[n -> <|ones[n] -> 3^n|>, {n, 0, KH + 1}]];
Em = Association[Table[n -> <|zeros[n] -> (-1)^n|>, {n, 0, KH + 1}]];
intA[a_Association] := gclean[Merge[Join[{<||>}, KeyValueMap[Function[{w, c}, c # & /@ intW[1, w]], a]], Total]];
regA[a_Association] := gclean[Merge[Join[{<||>}, KeyValueMap[Function[{w, c}, c # & /@ regG[w]], a]], Total]];
t0 = AbsoluteTime[];
T1w = Map[regA[intA[#]] &, sMul[E3, h, NJ + 1]];
T2w = Map[regA[intA[#]] &, sMul[sMul[Em, E3, NJ], sMul[h, h, NJ], NJ]];
Print["words: T1 orders ", Keys[T1w], ", T2 orders ", Keys[T2w], "; distinct words ", Length[Union[Flatten[Keys /@ Join[Values[T1w], Values[T2w]], 1]]],
  "  [", Round[AbsoluteTime[] - t0], " s]"];
(* word ODE in log variables: t = e^s on [e^s0, 1/2], 1 - t = e^-sg on [1/2, 1 - e^-sg1] *)
gNumLog[need0_List] := Module[{need = DeleteCases[Union[need0], {}], allw, L, idx, rk, lt, f1, f2, s0 = -150, s1, sg1 = 150, wp = 70, v1, v2},
   allw = Union[Flatten[Table[Drop[w, j], {w, need}, {j, 0, Length[w] - 1}], 1]]; L = Length[allw]; idx = Association[Thread[allw -> Range[L]]];
   rk = Table[If[Length[w] == 1, 0, idx[Rest[w]]], {w, allw}] + 1; lt = First /@ allw;
   If[! SubsetQ[{0, 1}, Union[lt]] || AnyTrue[allw, Last[#] =!= 1 &], Print["gNumLog: words outside {0,1} or ending in 0"]; Exit[3]];
   s1 = -Log[2];
   f1[s_?NumericQ, v_?VectorQ] := With[{pv = Prepend[v, 1][[rk]]}, pv ((1 - lt) - lt Exp[s]/(1 - Exp[s]))];
   f2[g_?NumericQ, v_?VectorQ] := With[{pv = Prepend[v, 1][[rk]]}, pv ((1 - lt) Exp[-g]/(1 - Exp[-g]) - lt)];
   v1 = NDSolveValue[{vv'[s] == f1[s, vv[s]], vv[s0] == ConstantArray[0, L]}, vv[N[s1, wp]], {s, s0, N[s1, wp]}, WorkingPrecision -> wp,
     PrecisionGoal -> 36, AccuracyGoal -> 36, MaxSteps -> 10^7, Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   v2 = NDSolveValue[{vv'[g] == f2[g, vv[g]], vv[N[-s1, wp]] == v1}, vv[sg1], {g, N[-s1, wp], sg1}, WorkingPrecision -> wp,
     PrecisionGoal -> 36, AccuracyGoal -> 36, MaxSteps -> 10^7, Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   Association[Table[w -> v2[[idx[w]]], {w, need}]]];
gv = gNumLog[Flatten[Keys /@ Join[Values[T1w], Values[T2w]], 1]];
Print["word values: ", Length[gv], "  [", Round[AbsoluteTime[] - t0], " s];  check G(0,1;1) = -zeta2: ", N[Lookup[gv, Key[{0, 1}], 0] + Zeta[2], 5],
  ", G(0,0,1;1) = -zeta3: ", N[Lookup[gv, Key[{0, 0, 1}], 0] + Zeta[3], 5]];
numA[a_Association] := Total[KeyValueMap[#2 If[#1 === {}, 1, gv[#1]] &, a]];
T1n = numA /@ T1w; T2n = numA /@ T2w;
bcS = Series[Gamma[-eps]^2/Gamma[-2 eps], {eps, 0, NJ + 1}]; gpS = Series[Gamma[-eps]^4/Gamma[-2 eps]^2 Gamma[1 + eps] Gamma[1 + 3 eps]/Gamma[2 + 4 eps], {eps, 0, NJ}];
bc[k_] := SeriesCoefficient[bcS, k];
cJ = Table[{k, N[SeriesCoefficient[gpS, k], 50] - 2 Sum[N[bc[i], 50] Lookup[T1n, k - i, 0], {i, -1, k + 1}] + Lookup[T2n, k, 0]}, {k, -2, NJ}];
Print["J2 coefficients (k, c_k): ", InputForm[N[cJ, 30]]];
Put[<|"NJ" -> NJ, "c" -> N[cJ, 40]|>, odir <> "allch_e/n4_J2.m"];
Put[<|"T1" -> T1w, "T2" -> T2w, "note" -> "J2 = Bc^2 Beta(1+eps,1+3eps) - 2 Bc T1 + T2, Bc = Gamma(-eps)^2/Gamma(-2eps); words G(w;1)"|>, odir <> "allch_e/n4_J2_words.m"];
(* checks *)
j2d[e0_] := NIntegrate[u^e0 (1 - u)^(3 e0) (Beta[-e0, -e0] - Beta[u, -e0, -e0])^2, {u, 0, 1/2, 1}, WorkingPrecision -> 40, PrecisionGoal -> 22, MaxRecursion -> 40];
Do[With[{d = j2d[e0], sr = Total[#[[2]] e0^#[[1]] & /@ cJ]}, Print["check eps = ", e0, ": direct ", N[d, 22], ", series ", N[sr, 22], ", rel. diff ", N[(sr - d)/d, 3]]],
  {e0, {-1/20, -1/50}}];
With[{e0 = -3/10}, Module[{tri},
   tri = NIntegrate[((x1 x2 + x1 + x2)^(-1 - e0) (1 + t x2)^(2 e0) (1 + (1 - t) x1)^(2 e0) /. {x1 -> v1/(1 - v1), x2 -> v2/(1 - v2)})/((1 - v1)^2 (1 - v2)^2),
     {v1, 0, 1}, {v2, 0, 1}, {t, 0, 1}, PrecisionGoal -> 6, MaxRecursion -> 30];
   Print["check three-fold (xi1, xi2, t) = J2 at eps = -3/10: ", N[tri, 10], " vs direct J2 ", N[j2d[e0], 12]]]];
