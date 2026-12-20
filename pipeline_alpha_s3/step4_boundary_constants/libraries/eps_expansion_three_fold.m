(* eps_expansion_three_fold.m (2026-12-06; notes item 170) = gpl3b.m with outer endpoint powers of any sign.  Needs eps_expansion_one_fold_endpoints.m (exact intT at singular endpoints,
   exact eulerSeries at endpoint powers <= -2) and eps_expansion_two_fold.m.
     J = Int [dz]_3 Prod z_i^(B_i - eps - 1) Prod_k (c_k . z)^-n_k,  c_k >= 0, zeros of the c_k (if any) all at the vertex i1;
     z_i1 = uu, z_i2 = (1-uu) x, z_i3 = (1-uu)(1-x):  J = Int_0^1 duu uu^(a - eps) (1-uu)^(b - 2 eps) F(uu),  a = B_i1 - 1, b = B_i2 + B_i3 - 1 - n_e,
     F(uu) = Int_0^1 dx x^(B_i2 - 1 - eps) (1-x)^(B_i3 - 1 - eps) Rt(uu, x),  Rt = forms with (1-uu) taken out of those vanishing at i1 (total power n_e).
   F is smooth on [0,1] (letters outside [0,1]); F^(j)(u0) = the one-fold integral of d^j Rt/duu^j at uu = u0 (eulerSeries).
   Outer Hermite subtraction: P(uu) of degree na + nb - 1 (na = max(0,-a), nb = max(0,-b)) matching F^(j)(0), j < na, and F^(j)(1), j < nb;
     J = Sum_j P_j Beta(a + j + 1 - eps, b + 1 - 2 eps) + Int uu^(a-eps)(1-uu)^(b-2eps) (F - P)   (remainder integrable: expanded in eps; F by
     the fibration of the inner words, P subtracted from the empty word; pieces integrated by intW, exact for poles of any order at 0, 1).
   Output: orders -4..K (position k + 5), Association word -> coefficient (G1c[...] constants inside coefficients). *)
expLW[L_, k_] := expLW[L, k] = If[k == 0, <|{} -> 1|>, (1/k) # & /@ gmul[expLW[L, k - 1], L]];
esConst[es_] := Sum[eps^(k - 3) Total[KeyValueMap[#2 If[#1 === {}, 1, G1c[#1]] &, es[[k]]]], {k, Length[es]}];
multiFoldSeries[Bw_List, forms_List, K_Integer] := multiFoldSeries[Bw, forms, K, 0];
multiFoldSeries[Bw_List, forms_List, K_Integer, i1p_Integer] := Module[{i1, i2, i3, ne, Rt, a, b, na, nb, inn, U, Lu = <|{0} -> -1, {1} -> -2|>, outW,
    P, pc, d0, d1, sol, rules, Pser, bet, rem},
   i1 = If[i1p > 0, i1p, First[Ordering[Bw, -1]]]; {i2, i3} = DeleteCases[{1, 2, 3}, i1];
   ne = Total[Select[forms, #[[1, i1]] == 0 &][[All, 2]]];
   Rt = Product[If[f[[1, i1]] == 0, (f[[1, i3]] + (f[[1, i2]] - f[[1, i3]]) x)^(-f[[2]]),
       (f[[1, i1]] uu + (1 - uu) (f[[1, i3]] + (f[[1, i2]] - f[[1, i3]]) x))^(-f[[2]])], {f, forms}];
   a = Bw[[i1]] - 1; b = Bw[[i2]] + Bw[[i3]] - 1 - ne; na = Max[0, -a]; nb = Max[0, -b];
   inn = eulerSeries[Bw[[i2]] - 1, -1, Bw[[i3]] - 1, -1, Rt, {}, K];
   U = Table[gclean[toU[Merge[Join[{<||>}, KeyValueMap[(canonL /@ #1) -> #2 &, inn[[k + 3]]]], Total]]], {k, -2, K}];
   (* Hermite polynomial in uu, symbolic data d0[j] = F^(j)(0), d1[j] = F^(j)(1) *)
   P = If[na + nb == 0, 0, Sum[pc[j] uu^j, {j, 0, na + nb - 1}]];
   If[na + nb > 0, sol = First[Solve[Join[Table[(D[P, {uu, j}] /. uu -> 0) == d0[j], {j, 0, na - 1}], Table[(D[P, {uu, j}] /. uu -> 1) == d1[j], {j, 0, nb - 1}]],
        Table[pc[j], {j, 0, na + nb - 1}]]]; P = Expand[P /. sol]];
   rules = Join[Table[d0[j] -> esConst[eulerSeries[Bw[[i2]] - 1, -1, Bw[[i3]] - 1, -1, Together[D[Rt, {uu, j}] /. uu -> 0], {}, K + na + nb + 2]], {j, 0, na - 1}],
     Table[d1[j] -> esConst[eulerSeries[Bw[[i2]] - 1, -1, Bw[[i3]] - 1, -1, Together[D[Rt, {uu, j}] /. uu -> 1], {}, K + na + nb + 2]], {j, 0, nb - 1}]];
   Pser = Expand[P /. rules];
   bet = If[na + nb == 0, 0, Expand[Normal[Series[Sum[Coefficient[P, uu, j] Beta[a + j + 1 - eps, b + 1 - 2 eps], {j, 0, na + nb - 1}], {eps, 0, K + 4}]] /. rules]];
   (* remainder: inner orders j, the eps^j part of P subtracted from the empty word *)
   U = Table[gclean[Merge[{U[[j + 3]], <|{} -> -Expand[Coefficient[Expand[Pser], eps, j]]|>}, Total]], {j, -2, K}];
   If[! AllTrue[Flatten[Table[FactorList[Denominator[Together[c]]][[All, 1]], {u0, U}, {c, Values[u0]}]], Exponent[# /. uu -> x, x] <= 1 &],
    Throw["multiFold: non-linear denominator in the outer variable"]];
   outW = x^a (1 - x)^b;
   rem = Table[If[k < -2, <||>, gclean[Merge[Join[{<||>}, Flatten[Table[KeyValueMap[Function[{v, c}, intW[outW (c /. uu -> x), v]],
           gclean[gmul[expLW[Lu, k - j], U[[j + 3]]]]], {j, -2, k}]]], Total]]], {k, -4, K}];
   Table[gclean[Merge[{rem[[k + 5]], <|{} -> Coefficient[bet, eps, k]|>}, Total]], {k, -4, K}]];
