(* region_nested_dots.m (2026-12-08, notes item 191(c)): nested three-particle cut with general indices of the cut lines (dots) and of the collinear line.
   The region integral is the discontinuity of the uncut one, so a cut line of index a enters as a propagator of index a (as the dotted cut lines
   of the sunrise type, x110c).  Inner bubble (a_i, a_j) -> (-K^2)^(d/2 - a_ij) Gamma(a_ij - d/2)/(Gamma(a_i) Gamma(a_j)) w^(1-eps-a_i) (1-w)^(1-eps-a_j);
   K-line index a_K = a_c + a_ij - d/2; outer bubble (a_K, a_m) -> (-y)^(d - a_tot) Gamma(a_tot - d)/(Gamma(a_K) Gamma(a_m)) u^(1-eps-a_K) (1-u)^(1-eps-a_m).
   With z_i = u w, z_j = u (1-w), z_m = 1-u ([dz]_3 = u du dw): Int [dz]_3 Prod z^(1-eps-a) (z_i + z_j)^(-a_c) x trees, numerators (multiSpec, bv = 2 - a).
   Exponent 4 - 2 eps - a_tot, a_tot = a_cut + a_c.  Unit indices: Gamma(eps) Gamma(2 eps)/Gamma(1+eps) (nestSpec); a_c <= -1: nestSpecN. *)
nestSpecD[tr_, m_, pre0_, ac_, a3_] := Module[{pr = DeleteCases[{1, 2, 3}, m], num = Select[tr, #[[3]] < 0 &], den = Select[tr, #[[3]] > 0 &], aij, aK, G, nf, tf},
   aij = a3[[pr[[1]]]] + a3[[pr[[2]]]]; aK = ac + aij - 2 + eps;
   G = pre0 Gamma[aij - 2 + eps]/(Gamma[a3[[pr[[1]]]]] Gamma[a3[[pr[[2]]]]]) Gamma[Total[a3] + ac - 4 + 2 eps]/(Gamma[aK] Gamma[a3[[m]]]);
   nf = ReplacePart[{1, 1, 1}, m -> 0];
   If[AnyTrue[a3, # < 1 &], AppendTo[whyNone, "nested: cut line with index < 1"]; Return[None, Module]];
   tf = multiSpec[2 - a3, Join[If[ac > 0, {{nf, ac}}, {}], Table[{treeC[t[[1]], t[[2]]], t[[3]]}, {t, den}]],
     Expand[If[ac < 0, (nf . {z1, z2, z3})^(-ac), 1] Product[(treeC[t[[1]], t[[2]]] . {z1, z2, z3})^(-t[[3]]), {t, num}]], G];
   If[tf === None || MemberQ[tf, None], None, tf]];
