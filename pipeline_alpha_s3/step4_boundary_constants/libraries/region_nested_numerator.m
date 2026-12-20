(* region_nested_numerator.m (2026-12-08; notes item 190): class -2 three-particle cut whose collinear line (momentum q_i + q_j of two cut lines, C = 0 or +-cX)
   is a NUMERATOR, index ac <= -1.  Nested bubbles with the collinear index ac: inner bubble (1,1) -> (-K^2)^(-eps) Gamma(eps) w^(-eps)(1-w)^(-eps),
   K-line index aK = eps + ac, outer bubble (aK, 1): x^(1 - ac - 2 eps) (1-x)^(-eps) Gamma(2 eps + ac - 1)/Gamma(eps + ac), region exponent 1 - ac - 2 eps.
   ac = 1 is nestSpec.  Dirichlet form (several trees or c_i != c_j): Int [dz]_3 Prod z^-eps (z_i + z_j)^(-ac) Prod trees -> multiSpec (gpl3c). *)
nestSpecN[tr_, m_, pre0_, ac_] := Module[{pr = DeleteCases[{1, 2, 3}, m], num = Select[tr, #[[3]] < 0 &], den = Select[tr, #[[3]] > 0 &],
    G = pre0 Gamma[eps] Gamma[2 eps + ac - 1]/Gamma[eps + ac], nf = ReplacePart[{1, 1, 1}, m -> 0], zs, cr, ea0 = 0, eb0 = 0, R0 = 1, pf = 1, cc, n},
   If[Length[den] > 1 || (Length[den] == 1 && (cc = treeC[den[[1, 1]], den[[1, 2]]]; cc[[pr[[1]]]] != cc[[pr[[2]]]])),
    With[{tf = multiSpec[{1, 1, 1}, Table[{treeC[t[[1]], t[[2]]], t[[3]]}, {t, den}],
         Expand[(nf . {z1, z2, z3})^(-ac) Product[(treeC[t[[1]], t[[2]]] . {z1, z2, z3})^(-t[[3]]), {t, num}]], G]},
     Return[If[tf === None || MemberQ[tf, None], None, tf], Module]]];
   zs = ConstantArray[0, 3]; zs[[m]] = 1 - x; zs[[pr[[1]]]] = x w; zs[[pr[[2]]]] = x (1 - w);
   If[den =!= {}, n = den[[1, 3]]; cc = treeC[den[[1, 1]], den[[1, 2]]];
    If[cc[[m]] cc[[pr[[1]]]] < 0 || (cc[[m]] == 0 && cc[[pr[[1]]]] == 0), AppendTo[whyNone, "nested(num): tree changes sign or vanishes"]; Return[None, Module]];
    With[{r = specLin[cc[[m]], cc[[pr[[1]]]] - cc[[m]], -n]}, ea0 = r[[1]]; eb0 = r[[2]]; R0 = r[[3]]; pf = r[[4]]]];
   cr = CoefficientRules[Expand[Product[(treeC[t[[1]], t[[2]]] . zs)^(-t[[3]]), {t, num}]], {x, w}];
   Table[{r[[2]] pf G Gamma[1 + r[[1, 2]] - eps] Gamma[1 - eps]/Gamma[2 + r[[1, 2]] - 2 eps],
     {ea0 + r[[1, 1]] + 1 - ac, -2, eb0, -1, Together[R0], {}}}, {r, cr}]];
