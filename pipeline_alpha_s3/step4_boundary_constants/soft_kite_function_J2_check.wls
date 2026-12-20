(* soft_kite_function_J2.wls (2026-12-08, notes item 200): eps-expansion of the soft-kite function of type N4 (aq = {1,1}),
     J2(eps) = Int_0^1 du u^eps (1-u)^(3 eps) Phi(u)^2,   Phi(u) = Int_u^1 dt (t (1-t))^(-1-eps) = Bc - u^-eps h(u),  Bc = B(-eps,-eps),
     h(u) = Int_0^1 ds s^(-1-eps) (1 - u s)^(-1-eps) = Sum_k eps^k h_k(u):  h' = eps h/u + (1-u)^(-1-eps)/u,  h(0) = -1/eps, so
     h_-1 = -1,  h_0 = -G(1;u),  h_k = G(0, h_(k-1)) + (-1)^k [G(0,1^k;u) - G(1^(k+1);u)].
   J2 = Bc^2 Beta(1+eps,1+3eps) - 2 Bc T1 + T2,  T1 = Int (1-u)^(3eps) h,  T2 = Int u^-eps (1-u)^(3eps) h^2  (integrands without endpoint
   poles: expanded under the integral).  Words at 1 (letters 0, 1, shuffle-regularized) by power series at 1/2 and path composition, 40 digits.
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
T2w = Map[regA[intA[#]] &, sMul[sMul[Em, E3, NJ + 2], sMul[h, h, NJ], NJ]];   (* h^2 starts at eps^-2: Em E3 through NJ + 2 *)
Print["words: T1 orders ", Keys[T1w], ", T2 orders ", Keys[T2w], "; distinct words ", Length[Union[Flatten[Keys /@ Join[Values[T1w], Values[T2w]], 1]]],
  "  [", Round[AbsoluteTime[] - t0], " s]"];
(* words at 1 with letters 0, 1 (first letter 0, last letter 1): power series at t = 1/2 and Chen path composition,
   G(w;1) = Sum_i (-1)^i G(1 - a_i, ..., 1 - a_1; 1/2) G(a_(i+1), ..., a_n; 1/2);  words ending in 1 are power series in t:
   G(0,w';t) = Sum b_m t^m/m,  G(1,w';t) = -Sum_n t^n/n Sum_(m<n) b_m.  150 terms at 1/2: truncation below 10^-40. *)
Nt = 150;
serW[{}] := serW[{}] = N[Join[{1}, ConstantArray[0, Nt]], 80];
serW[w_List] := serW[w] = With[{b = serW[Rest[w]]}, If[First[w] === 0, Join[{0}, Table[b[[m + 1]]/m, {m, 1, Nt}]],
     Join[{0}, -Accumulate[Most[b]]/Range[Nt]]]];
halfW[w_List] := halfW[w] = If[w === {}, 1, serW[w] . (N[1/2, 80]^Range[0, Nt])];
gNumLog[need0_List] := Module[{need = DeleteCases[Union[need0], {}]},
   If[AnyTrue[need, ! SubsetQ[{0, 1}, Union[#]] || Last[#] =!= 1 || First[#] =!= 0 &], Print["gNum: word outside the scheme"]; Exit[3]];
   Association[Table[w -> Sum[(-1)^i halfW[Reverse[1 - Take[w, i]]] halfW[Drop[w, i]], {i, 0, Length[w]}], {w, need}]]];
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
If[False, With[{e0 = -3/10}, Module[{tri},
   tri = NIntegrate[((x1 x2 + x1 + x2)^(-1 - e0) (1 + t x2)^(2 e0) (1 + (1 - t) x1)^(2 e0) /. {x1 -> v1/(1 - v1), x2 -> v2/(1 - v2)})/((1 - v1)^2 (1 - v2)^2),
     {v1, 0, 1}, {v2, 0, 1}, {t, 0, 1}, PrecisionGoal -> 6, MaxRecursion -> 30];
   Print["check three-fold (xi1, xi2, t) = J2 at eps = -3/10: ", N[tri, 10], " vs direct J2 ", N[j2d[e0], 12]]]];]   (* three-fold check done in x166c_j2 *)
