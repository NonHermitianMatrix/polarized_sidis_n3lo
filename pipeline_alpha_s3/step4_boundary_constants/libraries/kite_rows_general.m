(* kite_rows_general.m = x164_kitegen.m with the kgDec precedence fix (2026-12-08, notes item 198): kite region rows of item 193 for every kite master (any linear trees, numerators).
   K_m = (-1)^Sum[idx] Gamma(1+2eps) J[S],  J[S] = Int dz_a dz_b rho S,  S = Prod_trees (E0 + Ea z_a + Eb z_b)^-index  (KTREE lines).
   (1) S = T_a(z_a) T_b(z_b): partial fractions in each variable -> basis g (one pole per leg); J[g] memoized; the images of g under
       a <-> b and (z_a, z_b) -> (1 - z_a, 1 - z_b) are equal, the one with the mildest endpoint at a = 1 is computed.
   (2) On z_b < z_a: z_a = a, z_b = a (1 - kappa)/(1 - kappa a) (item 176 trick 3):
         J = (1/eps) Int_0^1 dkappa P(kappa) I(kappa),  P = kappa^-eps A - r B,  A, B = Int_0^1 dv v^(eps, 2eps) (1 - kappa v)^(-1-eps),
         I = Int_0^1 da a^(-2eps) (1-a)^(-2eps) (1 - kappa a)^(2eps-1) [g(a, z_b) + g(z_b, a)],  r = Gamma(1+eps)^2/Gamma(1+2eps).
       Inner a-integrals by eulerSeries with kappa = uu symbolic, then fibG (eps_expansion_two_fold.m): words in kappa.  Log[1 - kappa] from the
       endpoint a = 1 (factor (1 - kappa a)^(2eps)) -> k! G(1^k; kappa).
   (3) kappa -> 1 (y = 1 - kappa): only the scale 1 - a ~ y; hard and collinear regions both scale as y^-1, one overlap, so
         (1 - kappa) I -> H_A + H_B log y,  H_B = -C exactly,  C = lim_(a->1) (1-a) lim_(z->0) z [g(a,z) + g(z,a)],
       H_A from the words (G(1^j v) = Sum G(1^i) G(v'), kgDec).  P -> y^-eps (1-r)/eps.  Int_0^1 y^(-1-eps) (H_A + H_B log y)
       = -H_A/eps - H_B/eps^2 exactly; the word integrals (intW, regularized) of the subtraction vanish, so rem = intW of P I.
   Orders: J through eps^Kj needs I through Kj+1, P through Kj+3 ((1-r)/eps = O(eps)).  Needs eps_expansion_one_fold_endpoints.m, eps_expansion_two_fold.m.
   Symbols kza, kzb (tree variables), uu (kappa), x (integration variable). *)
kgCl[p_Association] := Select[Map[Together, p], # =!= 0 &];
kgMul[A_Association, B_Association, Kx_Integer] := If[Length[A] == 0 || Length[B] == 0, <||>, Association[Table[n -> kgCl[Merge[Join[{<||>},
       Flatten[Table[If[KeyExistsQ[B, n - i], {gmul[A[i], B[n - i]]}, {}], {i, Keys[A]}], 1]], Total]], {n, Min[Keys[A]] + Min[Keys[B]], Kx}]]];
(* Log[1 - uu]^k in coefficients -> k! G(1^k; uu) *)
kgLogFix[a_Association] := Module[{out = {}},
   KeyValueMap[Function[{v, d}, With[{cl = CoefficientList[Expand[d /. Log[1 - uu] -> kLL], kLL]},
       Do[If[cl[[k + 1]] =!= 0, AppendTo[out, (cl[[k + 1]] k!) # & /@ gmul[<|ConstantArray[1, k] -> 1|>, <|v -> 1|>]]], {k, 0, Length[cl] - 1}]]], a];
   With[{res = kgCl[Merge[Join[{<||>}, out], Total]]}, If[! FreeQ[res, Log], Print["kiteGen: unexpected Log in coefficients: ",
      InputForm[Take[Union[Cases[res, _Log, Infinity]], UpTo[3]]]]; Exit[2]]; res]];
kgToK[es_List, ks_List] := Association[Table[k -> kgLogFix[gclean[toU[Merge[KeyValueMap[(canonL /@ #1) -> #2 &, es[[k + 3]]], Total]]]], {k, ks}]];
kgOrd[ex_, v_] := Exponent[Expand[ex], v, Min];
kgSI[g_] := Together[(g /. {kza -> x, kzb -> x (1 - uu)/(1 - uu x)}) + (g /. {kza -> x (1 - uu)/(1 - uu x), kzb -> x})];
kgEnd[g_] := With[{t = kgSI[g]}, {kgOrd[Numerator[t], x] - kgOrd[Denominator[t], x],
    kgOrd[Numerator[t] /. x -> 1 - ktt, ktt] - kgOrd[Denominator[t] /. x -> 1 - ktt, ktt]}];
kgInner[g_, KI_Integer] := kgInner[g, KI] = Module[{SI = kgSI[g], ab = kgEnd[g], R, es},
   R = Together[SI x^-ab[[1]] (1 - x)^-ab[[2]]/(1 - uu x)];
   es = Catch[eulerSeries[ab[[1]], -2, ab[[2]], -2, R, {{1/uu, 2}}, KI]];
   If[StringQ[es], Print["kiteGen: ", es, " for g = ", InputForm[g]]; Exit[2]];
   es = Catch[kgToK[es, Range[-2, KI]]];
   If[StringQ[es], Print["kiteGen: ", es, " for g = ", InputForm[g]]; Exit[2]];
   es];
kgP[KP_Integer] := kgP[KP] = Module[{A, B, ke, rr},
   A = kgToK[eulerSeries[0, 1, 0, 0, 1/(1 - uu x), {{1/uu, -1}}, KP], Range[0, KP]];
   B = kgToK[eulerSeries[0, 2, 0, 0, 1/(1 - uu x), {{1/uu, -1}}, KP], Range[0, KP]];
   ke = Association[Table[k -> <|ConstantArray[0, k] -> (-1)^k|>, {k, 0, KP}]];
   rr = Association[Table[k -> <|{} -> -SeriesCoefficient[Gamma[1 + eps]^2/Gamma[1 + 2 eps], {eps, 0, k}]|>, {k, 0, KP}]];
   Merge[{kgMul[ke, A, KP], kgMul[rr, B, KP]}, kgCl[Merge[#, Total]] &]];
(* G(1^j v; kappa) = Sum_i G(1^i; kappa) Sum_v' d G(v'; kappa), v' not starting with 1:  kgDec[w] = <|i -> <|v' -> d|>|> *)
kgDec[w_List] := kgDec[w] = If[w === {} || First[w] =!= 1, <|0 -> <|w -> 1|>|>,
   Module[{j = LengthWhile[w, # === 1 &], v, lead, ins},
    v = Drop[w, j];
    If[v === {}, Return[<|j -> <|{} -> 1|>|>, Module]];
    lead = Association[KeyValueMap[Function[{i, a}, (i + 1) -> Map[((i + 1) #) &, a]], kgDec[Join[ConstantArray[1, j - 1], v]]]];   (* G(1) G(1^i) = (i+1) G(1^(i+1)) *)
    ins = Table[kgDec[Join[ConstantArray[1, j - 1], Insert[v, 1, p]]], {p, 2, Length[v] + 1}];
    Association[KeyValueMap[#1 -> kgCl[(1/j) # & /@ #2] &, Merge[Join[{lead}, Map[(-1) # & /@ # &, ins, {2}]], Merge[#, Total] &]]]]];
gW1[a_Association] := Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, a]];
kgC[g_] := With[{t = Together[kzz ((g /. {kza -> kaa, kzb -> kzz}) + (g /. {kza -> kzz, kzb -> kaa}))] /. kzz -> 0}, Together[(1 - kaa) t] /. kaa -> 1];
kiteBasis[g_, Kj_Integer] := kiteBasis[g, Kj] = Module[{KI = Kj + 1, KP = Kj + 3, Ik, P, F, H, HA, Cc, dens, ps, rem, sing, Jx, t0 = AbsoluteTime[]},
   Ik = kgInner[g, KI]; P = kgP[KP]; F = kgMul[P, Ik, KI];
   dens = Union[Flatten[Table[FactorList[Denominator[Together[c]]][[All, 1]], {a, Values[F]}, {c, Values[a]}]]];
   If[AnyTrue[dens, Exponent[#, uu] > 1 &], Print["kiteGen: non-linear denominator in kappa for g = ", InputForm[g]]; Exit[2]];
   H = Table[Module[{acc = <||>}, KeyValueMap[Function[{w, c}, With[{rw = Together[(1 - uu) c]},
         If[(Denominator[rw] /. uu -> 1) === 0, Print["kiteGen: pole of order > 1 at kappa = 1 for g = ", InputForm[g]]; Exit[2]];
         With[{r1 = Together[rw /. uu -> 1]}, If[r1 =!= 0, KeyValueMap[Function[{i, a}, acc = Merge[{acc, <|i -> r1 gW1[a]/i!|>}, Total]], kgDec[w]]]]]],
       Lookup[Ik, k, <||>]]; acc], {k, -2, KI}];
   If[AnyTrue[H, Function[h, AnyTrue[Keys[h], # >= 2 && Together[h[#]] =!= 0 &]]], Print["kiteGen: log^m (1-kappa), m >= 2, in (1-kappa) I for g = ", InputForm[g]]];
   HA = Table[Lookup[H[[k + 3]], 0, 0], {k, -2, KI}]; Cc = kgC[g];
   kgHBchk[g] = Table[{k, Lookup[H[[k + 3]], 1, 0], If[k == 0, -Cc, 0]}, {k, -2, KI}];
   ps = Table[SeriesCoefficient[(1 - Gamma[1 + eps]^2/Gamma[1 + 2 eps])/eps, {eps, 0, j}], {j, 0, Kj + 5}];
   rem = Association[KeyValueMap[Function[{n, a}, n -> gW1[gclean[Merge[Join[{<||>}, KeyValueMap[Function[{w, c}, intW[c /. uu -> x, w]], a]], Total]]]], F]];
   sing = Sum[ps[[j + 1]] eps^j, {j, 0, Kj + 5}] (-Sum[HA[[k + 3]] eps^k, {k, -2, KI}]/eps + Cc/eps^2);
   Jx = Expand[(Total[KeyValueMap[#2 eps^#1 &, rem]] + sing)/eps] /. G1c -> G1;
   Print["   kiteGen basis ", InputForm[g], " (endpoints ", kgEnd[g], ", C = ", Cc, "): ", Round[AbsoluteTime[] - t0], " s"];
   Expand[Sum[eps^o Coefficient[Jx, eps, o], {o, -3, Kj}]]];
(* basis decomposition of S: monic linear factors, canonical image (mildest endpoint at a = 1, then at a = 0) *)
kgNorm[t_] := Module[{c = 1, g = 1},
   Do[With[{f = p[[1]], e = p[[2]]}, If[FreeQ[f, kza | kzb], c = c f^e,
      With[{v = If[FreeQ[f, kza], kzb, kza]}, With[{lc = Coefficient[f, v, Exponent[f, v]]}, c = c lc^e; g = g Expand[f/lc]^e]]]], {p, FactorList[Together[t]]}];
   {c, g}];
kgImg[g_] := Module[{im = Together /@ {g, g /. {kza -> kzb, kzb -> kza}, g /. {kza -> 1 - kza, kzb -> 1 - kzb}, g /. {kza -> 1 - kzb, kzb -> 1 - kza}}},
   First[SortBy[im, {-kgEnd[#][[2]] &, -kgEnd[#][[1]] &, ToString[InputForm[#]] &}]]];
kgTerms[S_] := Module[{e = Expand[Apart[#, kzb] & /@ Expand[Apart[Together[S], kza]]], ts},
   ts = If[Head[e] === Plus, List @@ e, {e}];
   Merge[Table[With[{cg = kgNorm[t]}, <|kgImg[cg[[2]]] -> cg[[1]]|>], {t, ts}], Total]];
kiteGenS[S_, Kj_Integer] := Expand[Total[KeyValueMap[#2 kiteBasis[#1, Kj] &, kgTerms[S]]]];
(* rhs of a kite row in the units of specRhsF; sgn = (-1)^Sum[idx] *)
kiteRhsG[lam_, k_, spv_, K_, sgn_, S_] := Module[{nrm, lo, Kj, s},
   nrm = Sin[Pi (-1 - 2 eps)]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k;
   lo = With[{t = Series[nrm, {eps, 0, 2}]}, t[[4]]/t[[6]]];
   Kj = K - lo;
   s = Series[nrm sgn Gamma[1 + 2 eps] (kiteGenS[S, Kj] + O[eps]^(Kj + 1)), {eps, 0, K}];
   If[s[[5]]/s[[6]] <= K, Print["kiteRhsG: J too short for K = ", K]];
   Expand[Normal[s]]];
(* KTREE lines (x149_kitetrees.py): fam, index, trees {line, index, E0, Ea, Eb} -> <|idx -> {sgn, S}|> *)
ktFile[fam_, file_] := Association[Cases[StringSplit[First[StringSplit[#, " | "]]] & /@ Import[file, "Lines"],
    {"KTREE", fam, ix_, tr__} :> With[{idx = ToExpression["{" <> ix <> "}"], trs = ToExpression /@ {tr}},
      idx -> {(-1)^Total[idx], Product[(t[[3]] + t[[4]] kza + t[[5]] kzb)^-t[[2]], {t, trs}]}]]];
