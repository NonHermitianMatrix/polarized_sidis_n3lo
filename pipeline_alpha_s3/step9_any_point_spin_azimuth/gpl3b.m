(* gpl3b.m = gpl3.m + forms with one zero coefficient (all at the same index i1, put on the outer variable: c.z = (1-uu) l(x),
   the factor (1-uu)^-n cancels against (1-uu)^(B2+B3-1) when B2 + B3 - n >= 1, which is the convergence condition on that edge).
   gpl3.m (2026-12-06; notes item 170): simplex integrals with ANY number of linear forms of integer powers (sunrise type with several trees);
   needs gpl_int.m and gpl2.m.
     J = Int [dz]_3 Prod_i z_i^(B_i - eps - 1) Prod_k (c_k . z)^-n_k,   all c_k > 0 componentwise, B_i integers;
   z_i1 = uu, z_i2 = (1 - uu) x, z_i3 = (1 - uu)(1 - x),  [dz]_3 = (1 - uu) duu dx:
     J = Int_0^1 duu uu^(B1 - 1 - eps) (1 - uu)^(B2 + B3 - 1 - 2 eps) Int_0^1 dx x^(B2 - 1 - eps) (1 - x)^(B3 - 1 - eps) Prod_k (A_k(uu) + B_k(uu) x)^-n_k.
   The forms carry integer powers only, so the inner Euler integral has no eps-power factors: its Hermite data are rational in uu and its letters are
   the roots s_k(uu) = -A_k/B_k (Moebius in uu; outside [0,1] because the forms are positive on the simplex).  Inner: eulerSeries with uu symbolic;
   fibration in uu (fibG, base point 0); outer: uu^-eps (1-uu)^-2eps = exp(eps(-G(0;uu) - 2 G(1;uu))) shuffled with the uu-words, then intW.
   Requires B_i1 >= 1 and B_i2 + B_i3 >= 1 (i1 = largest weight): the outer integral has no singular endpoint power; the inner one may (Hermite).
   Output: orders -2..K (position k + 3), Association word -> coefficient (G1c[...] boundary constants inside coefficients). *)
expLW[L_, k_] := expLW[L, k] = If[k == 0, <|{} -> 1|>, (1/k) # & /@ gmul[expLW[L, k - 1], L]];
multiFoldSeries[Bw_List, forms_List, K_Integer] := multiFoldSeries[Bw, forms, K, 0];
multiFoldSeries[Bw_List, forms_List, K_Integer, i1p_Integer] := Module[{i1, i2, i3, R, inn, U, Lu = <|{0} -> -1, {1} -> -2|>, outW, ne},
   i1 = If[i1p > 0, i1p, First[Ordering[Bw, -1]]]; {i2, i3} = DeleteCases[{1, 2, 3}, i1];
   ne = Total[Select[forms, #[[1, i1]] == 0 &][[All, 2]]];     (* forms vanishing on the edge z_i1 = 1: exact factor (1-uu)^-n *)
   If[Bw[[i1]] < 1 || Bw[[i2]] + Bw[[i3]] - ne < 1, Throw["multiFold: endpoint powers"]];
   R = Product[(f[[1, i1]] uu + (1 - uu) (f[[1, i3]] + (f[[1, i2]] - f[[1, i3]]) x))^(-f[[2]]), {f, forms}];
   inn = eulerSeries[Bw[[i2]] - 1, -1, Bw[[i3]] - 1, -1, R, {}, K];
   U = Table[gclean[toU[Merge[Join[{<||>}, KeyValueMap[(canonL /@ #1) -> #2 &, inn[[k + 3]]]], Total]]], {k, -2, K}];
   If[! AllTrue[Flatten[Table[FactorList[Denominator[Together[c]]][[All, 1]], {u0, U}, {c, Values[u0]}]], Exponent[# /. uu -> x, x] <= 1 &],
    Throw["multiFold: non-linear denominator in the outer variable"]];
   outW = x^(Bw[[i1]] - 1) (1 - x)^(Bw[[i2]] + Bw[[i3]] - 1);
   Table[gclean[Merge[Join[{<||>}, Flatten[Table[KeyValueMap[Function[{v, c}, intW[outW (c /. uu -> x), v]],
         gclean[gmul[expLW[Lu, k - j], U[[j + 3]]]]], {j, -2, k}]]], Total]], {k, -2, K}]];
