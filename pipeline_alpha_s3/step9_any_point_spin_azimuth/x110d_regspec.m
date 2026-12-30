(* x110d_regspec (2026-12-06; notes item 168): as x110c plus class -1 with a hard triangle (triSpec).
   x110c_regspec: as x110b_regspec.m, plus dotted cut lines in the sunrise type. Nested bubbles: a bubble (a1, a2)
   gives the light-cone fraction z of line 1 the density z^(d/2-a1-1) (1-z)^(d/2-a2-1) Gamma(a12-d/2)/(Gamma(a1)Gamma(a2)) (higher n.l terms vanish,
   nbar^2 = 0); nesting, the (1-z1) powers cancel:  K = (-1)^Sum[idx] Gamma(a-d)/Prod Gamma(a_i) Int [dz]_3 Prod z_i^(1-eps-a_i) Prod E^-n,
   exponent 4 - 2 eps - a  (unit indices: Gamma(2eps-1) (z1 z2 z3)^-eps, x109).  Dirichlet weights b_i = 2 - eps - a_i.
   --- x110b header: EXACT region data of a master at s23 -> 0.
   As x110_regspec.m, with: (i) every region class of the master is returned (class -1 and class -2, as x109 does);
   (ii) sunrise type: any number of numerator trees (polynomial in z: Dirichlet moments) and at most one denominator tree E = Sum c_i z_i:
        Int [dz]_3 z^(al - eps) E^-n = Prod Gamma(1+al_i-eps)/(Gamma(n) Gamma(3+|al|-3eps-n)) c_max^-n Int t^(n-1) (1-t)^(2+|al|-n-3eps) Prod_(j!=max) (1-x_j t)^(-1-al_j+eps)
        (Carlson's Dirichlet average, x_j = 1 - c_j/c_max);
   (iii) nested type (z_m = 1-u, z_i = u w, z_j = u (1-w)): numerator trees of any form (moments in w), at most one denominator tree with c_i = c_j,
        non-vanishing on the simplex;
   (iv) masters with more than one three-particle cut are refused (their regions would add).
   Spec: <|"cls", "aexp", "terms" -> {{pre, euler | None}, ...}|>,  K_m = Sum_terms pre * Int_0^1 x^(a+al eps) (1-x)^(b+be eps) R Prod (1-x/s)^(g eps).
   whyNone collects the reasons of refusals.  Needs G0, Xv, cX, sq, Gb (x109b_regionLP.m) and eulerSeries (gpl_int.m). *)
specLin[e0_, e1_, pw0_] := Which[e0 == 0, {pw0, 0, 1, e1^pw0}, e0 + e1 == 0, {0, pw0, 1, e0^pw0}, True, {0, 0, (e0 + e1 x)^pw0, 1}];
treeC[C_, sg_] := With[{e0 = -sq[C, 0], e1 = -sq[C, 1] + sq[C, 0]}, {e0 + e1 sg[[1]], e0 + e1 sg[[2]], e0}];   (* E = Sum_i c_i z_i *)
sunSpec[tr_, pre0_, ac_] := Module[{num = Select[tr, #[[3]] < 0 &], den = Select[tr, #[[3]] > 0 &], cr, n, cc, sgn = 1, im,
    bw = 2 - eps - ac, gcut = Gamma[Total[ac] - 4 + 2 eps]/Times @@ (Gamma /@ ac), sb = 6 - 3 eps - Total[ac]},
   If[Length[den] > 1, AppendTo[whyNone, "sunrise: " <> ToString[Length[den]] <> " denominator trees"]; Return[None, Module]];
   cr = CoefficientRules[Expand[Product[(treeC[t[[1]], t[[2]]] . {z1, z2, z3})^(-t[[3]]), {t, num}]], {z1, z2, z3}];
   If[den === {}, Return[Table[{r[[2]] pre0 gcut Product[Gamma[bw[[i]] + r[[1, i]]], {i, 3}]/Gamma[sb + Total[r[[1]]]], None}, {r, cr}], Module]];
   n = den[[1, 3]]; cc = treeC[den[[1, 1]], den[[1, 2]]];
   If[AllTrue[cc, # <= 0 &], cc = -cc; sgn = (-1)^n];
   If[Min[cc] < 0 || Max[cc] == 0, AppendTo[whyNone, "sunrise: tree changes sign or vanishes"]; Return[None, Module]];
   im = First[Ordering[cc, -1]];
   Table[Module[{al = r[[1]], eb = 5 - Total[ac] + Total[r[[1]]] - n, ebe = -3, R = 1, facs = {}},
     Do[With[{xj = 1 - cc[[j]]/cc[[im]], ij = 2 - ac[[j]] + al[[j]]}, Which[xj == 1, eb -= ij; ebe += 1, xj == 0, R *= 1,
         True, R *= (1 - xj x)^(-ij); AppendTo[facs, {1/xj, 1}]]], {j, DeleteCases[{1, 2, 3}, im]}];
     {r[[2]] sgn pre0 gcut Product[Gamma[bw[[i]] + al[[i]]], {i, 3}]/(Gamma[n] Gamma[sb + Total[al] - n]) cc[[im]]^-n,
      {n - 1, 0, eb, ebe, Together[R], facs}}], {r, cr}]];
nestSpec[tr_, m_, pre0_] := Module[{pr = DeleteCases[{1, 2, 3}, m], num = Select[tr, #[[3]] < 0 &], den = Select[tr, #[[3]] > 0 &], zs, cr,
    ea0 = 0, eb0 = 0, R0 = 1, pf = 1},
   If[Length[den] > 1, AppendTo[whyNone, "nested: 2 denominator trees"]; Return[None, Module]];
   zs = ConstantArray[0, 3]; zs[[m]] = 1 - x; zs[[pr[[1]]]] = x w; zs[[pr[[2]]]] = x (1 - w);
   If[den =!= {}, With[{n = den[[1, 3]], cc = treeC[den[[1, 1]], den[[1, 2]]]},
     If[cc[[pr[[1]]]] != cc[[pr[[2]]]], AppendTo[whyNone, "nested: denominator tree distinguishes the collinear pair"]; Return[None, Module]];
     If[cc[[m]] cc[[pr[[1]]]] < 0 || (cc[[m]] == 0 && cc[[pr[[1]]]] == 0), AppendTo[whyNone, "nested: tree changes sign or vanishes"]; Return[None, Module]];
     With[{r = specLin[cc[[m]], cc[[pr[[1]]]] - cc[[m]], -n]}, ea0 = r[[1]]; eb0 = r[[2]]; R0 = r[[3]]; pf = r[[4]]]]];
   cr = CoefficientRules[Expand[Product[(treeC[t[[1]], t[[2]]] . zs)^(-t[[3]]), {t, num}]], {x, w}];
   Table[{r[[2]] pf pre0 Gamma[eps] Gamma[2 eps]/Gamma[1 + eps] Gamma[1 + r[[1, 2]] - eps] Gamma[1 - eps]/Gamma[2 + r[[1, 2]] - 2 eps],
     {ea0 + r[[1, 1]], -2, eb0, -1, Together[R0], {}}}, {r, cr}]];
(* class -1 with a hard triangle (unit indices, one massless leg; x109): T = Gamma(1+eps)Gamma(-eps)Gamma(1-eps)/(eps Gamma(1-2eps)) (E_A^-eps - E_B^-eps)/(E_B - E_A),
   E = -P^2 of the two off-shell legs, linear in x.  Two one-fold terms; E_B - E_A must not vanish inside (0,1) (an endpoint zero is regularized
   analytically, the poles cancel between the terms); E_A, E_B must not change sign inside (0,1). *)
triSpec[idx_, iA_, iB_, hd_, tr_] := Module[{aA = idx[[iA]], aB = idx[[iB]], legs, ml, mv, ea, eb, R = 1, facs = {}, pre, okb = True, eAB, D0, D1, rD},
   legs = {{hd[[1, 1]] - hd[[2, 1]], hd[[1, 2]] - hd[[2, 2]]}, {hd[[2, 1]] - hd[[3, 1]], hd[[2, 2]] - hd[[3, 2]]}, {hd[[3, 1]] - hd[[1, 1]], hd[[3, 2]] - hd[[1, 2]]}};
   ml = Select[Range[3], legs[[#, 1]] . G0 . legs[[#, 1]] == 0 && (legs[[#, 2]] == 0 || Xv . legs[[#, 1]] == 0) &];
   If[ml === {}, AppendTo[whyNone, "class -1: hard triangle without massless leg"]; Return[Null, Module]];
   mv = Delete[legs, ml[[1]]];
   eAB = Table[{-sq[v[[1]], 0], -sq[v[[1]], -v[[2]]] + sq[v[[1]], 0]}, {v, mv}];   (* E = e0 + e1 x *)
   ea = 1 - aA; eb = 1 - aB;
   pre = (-1)^Total[idx] Gamma[aA + aB - 2 + eps]/(Gamma[aA] Gamma[aB]) Gamma[1 + eps] Gamma[-eps] Gamma[1 - eps]/(eps Gamma[1 - 2 eps]);
   Do[With[{e0 = -sq[t[[1]], 0], e1 = -sq[t[[1]], -t[[2]]] + sq[t[[1]], 0]}, With[{r = specLin[e0, e1, -t[[3]]]},
      If[(e0 == 0 && e1 == 0) || (t[[3]] > 0 && e0 (e0 + e1) < 0), okb = False]; ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]]]], {t, tr}];
   {D0, D1} = eAB[[2]] - eAB[[1]];
   If[(D0 == 0 && D1 == 0) || (D0 (D0 + D1) < 0), okb = False];
   If[AnyTrue[eAB, (#[[1]] == 0 && #[[2]] == 0) || #[[1]] (#[[1]] + #[[2]]) < 0 &], okb = False];
   If[! okb, AppendTo[whyNone, "class -1: hard triangle: tree, E_A, E_B or E_B - E_A vanishes inside (0,1)"]; Return[Null, Module]];
   rD = specLin[D0, D1, -1];
   <|"cls" -> "-1", "aexp" -> 2 - eps - aA - aB, "terms" -> Table[With[{e0 = eAB[[q, 1]], e1 = eAB[[q, 2]], sg = If[q == 1, 1, -1]},
        Which[e0 == 0, {sg pre rD[[4]] pw[e1, -eps], {ea + rD[[1]], -2, eb + rD[[2]], -1, Together[R rD[[3]]], facs}},
         e0 + e1 == 0, {sg pre rD[[4]] pw[e0, -eps], {ea + rD[[1]], -1, eb + rD[[2]], -2, Together[R rD[[3]]], facs}},
         True, {sg pre rD[[4]] pw[e0, -eps], {ea + rD[[1]], -1, eb + rD[[2]], -1, Together[R rD[[3]]], If[e1 == 0, facs, Append[facs, {-e0/e1, -1}]]}}]], {q, 2}]|>];
regionSpecs[lines_, idx_List] := Module[{pos = Flatten[Position[idx, x_ /; x > 0]], all = Flatten[Position[idx, x_ /; x != 0]], prs, out = {}},
   whyNone = {};
   (* class -1: X-bubble pair x hard bubble *)
   prs = Select[Tuples[pos, 2], #[[1]] != #[[2]] && lines[[#[[1]], 1]] == lines[[#[[2]], 1]] && lines[[#[[2]], 2]] - lines[[#[[1]], 2]] == cX &];
   If[Length[prs] > 1, AppendTo[whyNone, "class -1: several X-bubble pairs"]];
   If[Length[prs] == 1, Module[{iA = prs[[1, 1]], iB = prs[[1, 2]], u, w, tr = {}, hd = {}, ok = True},
      u = lines[[iA, 1]]; w = If[u[[1]] == 0, {1, 0}, {0, 1}];
      Do[Module[{al, be, C}, {al, be} = LinearSolve[Transpose[{u, w}], lines[[i, 1]]]; C = lines[[i, 2]] - al lines[[iA, 2]];
         If[be == 0, If[C . G0 . C == 0 && Xv . C == 0, ok = False, AppendTo[tr, {C, al, idx[[i]]}]], If[Abs[be] == 1, AppendTo[hd, {be C, be al, idx[[i]]}], ok = False]]],
       {i, DeleteCases[all, iA | iB]}];
      Which[! ok, AppendTo[whyNone, "class -1: line not tree/hard"],
       Length[hd] == 3 && AllTrue[hd[[All, 3]], # == 1 &], With[{r = triSpec[idx, iA, iB, hd, tr]}, If[AssociationQ[r], AppendTo[out, r]]],
       Length[hd] != 2 || ! AllTrue[hd[[All, 3]], # > 0 &], AppendTo[whyNone, "class -1: hard part with " <> ToString[Length[hd]] <> " lines / numerators"],
       True, Module[{aA = idx[[iA]], aB = idx[[iB]], h1 = hd[[1, 3]], h2 = hd[[2, 3]], dC = hd[[1, 1]] - hd[[2, 1]], dal = hd[[1, 2]] - hd[[2, 2]],
          ea, eb, eal = -1, ebe = -1, R = 1, facs = {}, pre, H0, H1, nH, okb = True},
         ea = 1 - aA; eb = 1 - aB; nH = 2 - h1 - h2;
         H0 = -sq[dC, 0]; H1 = -sq[dC, -dal] + sq[dC, 0];     (* -P^2 = H0 + H1 x;  (H - i0)^(nH - eps) *)
         pre = (-1)^Total[idx] Gamma[aA + aB - 2 + eps]/(Gamma[aA] Gamma[aB]) Gb[h1, h2, eps];
         Which[H0 == 0 && H1 == 0, okb = False,
          H0 == 0, ea += nH; eal -= 1; pre *= If[H1 > 0, H1^(nH - eps), (-H1)^(nH - eps) Exp[-I Pi (nH - eps)]],
          H0 + H1 == 0, eb += nH; ebe -= 1; pre *= If[H0 > 0, H0^(nH - eps), (-H0)^(nH - eps) Exp[-I Pi (nH - eps)]],
          True, If[H1 != 0 && 0 <= -H0/H1 <= 1, okb = False];
           pre *= If[H0 > 0, H0^(nH - eps), (-H0)^(nH - eps) Exp[-I Pi (nH - eps)]];
           If[H1 != 0, R *= (1 + H1 x/H0)^nH; AppendTo[facs, {-H0/H1, -1}]]];
         Do[With[{e0 = -sq[t[[1]], 0], e1 = -sq[t[[1]], -t[[2]]] + sq[t[[1]], 0]}, With[{r = specLin[e0, e1, -t[[3]]]},
            If[e0 == 0 && e1 == 0, okb = False]; If[t[[3]] > 0 && e0 (e0 + e1) < 0, okb = False]; ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]]]], {t, tr}];
         If[okb, AppendTo[out, <|"cls" -> "-1", "aexp" -> 2 - eps - aA - aB, "terms" -> {{pre, {ea, eal, eb, ebe, Together[R], facs}}}|>],
          AppendTo[whyNone, "class -1: hard momentum or tree vanishes inside (0,1)"]]]]]];
   (* class -2: three-particle cut, sunrise type or nested *)
   Module[{tri = Subsets[pos, {3}], cuts = {}},
    Do[Do[If[sg[[1]] lines[[t[[1]], 1]] + sg[[2]] lines[[t[[2]], 1]] + sg[[3]] lines[[t[[3]], 1]] == {0, 0} &&
         sg[[1]] lines[[t[[1]], 2]] + sg[[2]] lines[[t[[2]], 2]] + sg[[3]] lines[[t[[3]], 2]] == cX && lines[[t[[1]], 1]] != {0, 0}, AppendTo[cuts, {t, sg}]],
      {sg, Tuples[{1, -1}, 3]}], {t, tri}];
    Which[cuts === {}, Null,
     Length[Union[cuts[[All, 1]]]] > 1, AppendTo[whyNone, "class -2: several three-particle cuts"],
     True, Module[{t = cuts[[1, 1]], s = cuts[[1, 2]], tr = {}, col = {}, ok = True, pre0 = (-1)^Total[idx], terms},
      Do[Module[{mu = LinearSolve[Transpose[{lines[[t[[1]], 1]], lines[[t[[2]], 1]]}], lines[[i, 1]]], C, sig, cv3},
         sig = {mu[[1]] s[[1]], mu[[2]] s[[2]]}; C = lines[[i, 2]] - mu[[1]] lines[[t[[1]], 2]] - mu[[2]] lines[[t[[2]], 2]];
         Which[! SubsetQ[{-1, 0, 1}, sig], ok = False,
          C . G0 . C == 0 && Xv . C == 0,
           If[MemberQ[{{0, 0, 0}, cX, -cX}, C] && idx[[i]] == 1,
            With[{gam = Which[C == {0, 0, 0}, 0, C == cX, 1, True, -1]}, cv3 = {sig[[1]] + gam, sig[[2]] + gam, gam};
             If[Sort[Abs[cv3]] == {0, 1, 1} && Abs[Total[cv3]] == 2, AppendTo[col, Flatten[Position[Abs[cv3], 0]][[1]]], ok = False]], ok = False],
          True, AppendTo[tr, {C, sig, idx[[i]]}]]], {i, Complement[all, t]}];
      terms = Which[! ok, AppendTo[whyNone, "class -2: line not tree/collinear"]; None,
        Length[col] > 1, AppendTo[whyNone, "class -2: several collinear lines"]; None,
        col === {}, sunSpec[tr, pre0, idx[[t]]],
        Total[idx[[t]]] != 3, AppendTo[whyNone, "nested: dotted cut line"]; None,
        True, nestSpec[tr, col[[1]], pre0]];
      If[terms =!= None, AppendTo[out, <|"cls" -> If[col === {}, "-2", "-2n"], "aexp" -> If[col === {}, 4 - 2 eps - Total[idx[[t]]], -2 eps], "terms" -> terms|>]]]]];
   out];
(* numerical value of a spec at fixed eps (check against x109) *)
specNum[sp_, e0_] := Total[Function[tm, N[tm[[1]] /. eps -> e0, 20] If[tm[[2]] === None, 1, With[{eu = tm[[2]]},
      Quiet[NIntegrate[Evaluate[(x^(eu[[1]] + eu[[2]] eps) (1 - x)^(eu[[3]] + eu[[4]] eps) eu[[5]] Product[(1 - x/f[[1]])^(f[[2]] eps), {f, eu[[6]]}]) /. eps -> e0],
        {x, 0, 1}, WorkingPrecision -> 25, PrecisionGoal -> 12, MaxRecursion -> 40]]]]] /@ sp["terms"]];
(* eps-series (orders .. K) of R_m |sp|^(lam eps) sp^k (rhs of a region row, units of the cut sunrise), exact: G1[w] = G(w;1) *)
specRhs[sp_, lam_, k_, spv_, K_] := Module[{nrm},
   nrm = Sin[Pi sp["aexp"]]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k;
   Expand[Total[Function[tm, With[{isum = If[tm[[2]] === None, 1, With[{eu = tm[[2]]},
           With[{es = eulerSeries[eu[[1]], eu[[2]], eu[[3]], eu[[4]], eu[[5]], eu[[6]], K + 3]},
            Sum[Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, es[[j]]]] eps^(j - 3), {j, Length[es]}]]]]},
        Normal[Series[nrm tm[[1]] isum, {eps, 0, K}]]]] /@ sp["terms"]]]];
