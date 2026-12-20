(* x110q_regspec = x110p_regspec + class -1 with a hard three-mass triangle of type T_A/T_B, dots allowed (tri3Spec, term kind "t3": region_three_mass_triangle.m; notes item 187). *)
(* x110p_regspec = x110m_regspec with several forms at any endpoint powers (eps_expansion_three_fold.m: outer Hermite subtraction; orders -4..K).
   x110m_regspec = x110l_regspec + forms vanishing at different vertices by partial fractions (pfZeros); load after gpl_intb.m
   (exact eulerSeries at endpoint powers <= -2; notes item 170).
   x110l_regspec = x110k_regspec with two or more trees by the direct simplex integration (gpl3b.m) by default; twoForm only with
   tfTwo = True (its series is wrong beyond eps^1 when a letter tau_j(u) passes through infinity inside (0,1): F135, notes item 170);
   forms with one zero coefficient (one common edge) accepted.
   x110k_regspec = x110i_regspec + several denominator trees (multiSpec, gpl3.m; mfTwo = True also routes two trees there).
   x110i_regspec = x110g_regspec with monomial forms absorbed (oneForm) and edge poles refused in twoForm.
   x110g_regspec = x110e_regspec with one-fold rhs expanded to K - ord(prefactor) only.
   x110e_regspec (2026-12-06; notes item 168): as x110d plus two denominator linear forms (twoForm, eps_expansion_two_fold.m).
   x110d_regspec: as x110c plus class -1 with a hard triangle (triSpec).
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
   whyNone collects the reasons of refusals.  Needs G0, Xv, cX, sq, Gb (regions_leading_power.m) and eulerSeries (eps_expansion_one_fold.m). *)
specLin[e0_, e1_, pw0_] := Which[e0 == 0, {pw0, 0, 1, e1^pw0}, e0 + e1 == 0, {0, pw0, 1, e0^pw0}, True, {0, 0, (e0 + e1 x)^pw0, 1}];
treeC[C_, sg_] := With[{e0 = -sq[C, 0], e1 = -sq[C, 1] + sq[C, 0]}, {e0 + e1 sg[[1]], e0 + e1 sg[[2]], e0}];   (* E = Sum_i c_i z_i *)
(* two denominator linear forms (two-tree sunrise; nested with a tree that distinguishes the pair, L1 = z_i + z_j):
   Int [dz] Prod z^(beta - eps + al - 1) L1^-n1 L2^-n2 = Prod Gamma(beta_i + al_i - eps)/(Gamma(n1)Gamma(n2)Gamma(Sum beta + |al| - 3eps - N))
     Int_0^1 du u^(n1-1) (1-u)^(n2-1) c_ref(u)^-N Int_0^1 dt t^(N-1) (1-t)^(Sum beta + |al| - N - 1 - 3eps) Prod_(j != ref) (1 - t/tau_j(u))^(-beta_j - al_j + eps),
   c(u) = u c1 + (1-u) c2, tau_j = c_ref/(c_ref - c_j): Feynman parameter + Carlson; u = 0 carries the form with all coefficients > 0. -> eps_expansion_two_fold.m *)
(* x110i: one linear form, Carlson: Int [dz] Prod z^(beta + al - eps - 1) (c.z)^-n -> one-fold (as sunSpec with one tree) *)
oneForm[bv_, al_, c_, n_, coef_] := Module[{im = First[Ordering[c, -1]], eb = Total[bv] + Total[al] - n - 1, ebe = -3, R = 1, facs = {}},
   Do[With[{xj = 1 - c[[j]]/c[[im]], ij = bv[[j]] + al[[j]]}, Which[xj == 1, eb -= ij; ebe += 1, xj == 0, Null,
       True, R *= (1 - xj x)^(-ij); AppendTo[facs, {1/xj, 1}]]], {j, DeleteCases[{1, 2, 3}, im]}];
   {coef Product[Gamma[bv[[i]] + al[[i]] - eps], {i, 3}]/(Gamma[n] Gamma[Total[bv] + Total[al] - 3 eps - n]) c[[im]]^-n,
    {n - 1, 0, eb, ebe, Together[R], facs}}];
monoForms[bv_, mono_, rest_, poly_, coef_] := Module[{shift = ConstantArray[0, 3], fac = 1},
   Do[With[{f = First[FirstPosition[mm[[1]], q_ /; q != 0, {0}, {1}, Heads -> False]]}, shift[[f]] -= mm[[2]]; fac *= mm[[1, f]]^-mm[[2]]], {mm, mono}];
   Table[With[{al = r[[1]] + shift},
     If[rest === {}, {r[[2]] fac coef Product[Gamma[bv[[i]] + al[[i]] - eps], {i, 3}]/Gamma[Total[bv] + Total[al] - 3 eps], None},
      oneForm[bv, al, rest[[1, 1]], rest[[1, 2]], r[[2]] fac coef]]], {r, CoefficientRules[poly, {z1, z2, z3}]}]];
twoForm[bv_, c1in_, n1in_, c2in_, n2in_, poly_, pre_] := Module[{c1 = c1in, c2 = c2in, n1 = n1in, n2 = n2in, sg = 1, NN, ref, cu, cr, cr0, mono, rest},
   If[AllTrue[c1, # <= 0 &], c1 = -c1; sg *= (-1)^n1]; If[AllTrue[c2, # <= 0 &], c2 = -c2; sg *= (-1)^n2];
   If[Min[c1] < 0 || Min[c2] < 0 || Max[c1] == 0 || Max[c2] == 0, AppendTo[whyNone, "two forms: a form changes sign"]; Return[None, Module]];
   (* x110i: a form with one non-zero coefficient is a monomial c z_f: absorbed into the weight of z_f (al_f -> al_f - n); kept as a second form it
      makes an overlapping singularity at the corner (u, t) = (1, 1) whose pole the expansion under the integral loses (F124 m6, m8, m10) *)
   mono = Select[{{c1, n1}, {c2, n2}}, Count[#[[1]], q_ /; q != 0] == 1 &]; rest = Select[{{c1, n1}, {c2, n2}}, Count[#[[1]], q_ /; q != 0] > 1 &];
   If[mono =!= {}, Return[monoForms[bv, mono, rest, poly, sg pre], Module]];
   Which[Min[c2] > 0, Null, Min[c1] > 0, {c1, c2, n1, n2} = {c2, c1, n2, n1},
    True, AppendTo[whyNone, "two forms: both have a zero coefficient"]; Return[None, Module]];
   ref = SelectFirst[Range[3], c1[[#]] > 0 &, None];
   If[ref === None, AppendTo[whyNone, "two forms: no common positive reference"]; Return[None, Module]];
   NN = n1 + n2; cu = uu c1 + (1 - uu) c2; cr = cu[[ref]];
   Table[Module[{al = r[[1]], b2, Rt = 1, facsT = {}},
     b2 = Total[bv] + Total[al] - NN - 1;
     (* x110i: the form with a zero coefficient vanishes on an edge; the integral there must converge at eps = 0 *)
     If[Total[Pick[bv + al, Thread[c1 > 0]]] - n1 <= 0, AppendTo[whyNone, "two forms: pole on the edge where a form vanishes"]; Return[None, Module]];
     If[b2 < 0, AppendTo[whyNone, "two forms: inner endpoint power " <> ToString[b2]]; Return[None, Module]];
     Do[If[Together[cu[[j]] - cr] =!= 0, With[{tau = Together[cr/(cr - cu[[j]])]}, Rt *= (1 - x/tau)^(-bv[[j]] - al[[j]]); AppendTo[facsT, {tau, 1}]]],
      {j, DeleteCases[{1, 2, 3}, ref]}];
     {r[[2]] sg pre Product[Gamma[bv[[i]] + al[[i]] - eps], {i, 3}]/(Gamma[n1] Gamma[n2] Gamma[Total[bv] + Total[al] - 3 eps - NN]),
      {"2f", {n1 - 1, n2 - 1, cr^-NN}, {NN - 1, b2, -3, Rt, facsT}}}], {r, CoefficientRules[poly, {z1, z2, z3}]}]];
(* x110k: several denominator trees (gpl3.m): monomial forms absorbed; <= 1 form left -> monoForms; else every remaining form must be positive
   on the closed simplex; term {coef, {"mf", B, forms}} = coef Int [dz]_3 Prod z^(B - eps - 1) Prod (c.z)^-n *)
multiSpec[bv_, fsIn_, poly_, coef_] := Module[{fs, sg = 1, mono, rest},
   fs = Table[If[AllTrue[f[[1]], # <= 0 &], sg *= (-1)^f[[2]]; {-f[[1]], f[[2]]}, f], {f, fsIn}];
   If[AnyTrue[fs, Min[#[[1]]] < 0 || Max[#[[1]]] == 0 &], AppendTo[whyNone, "several forms: a form changes sign"]; Return[None, Module]];
   mono = Select[fs, Count[#[[1]], q_ /; q != 0] == 1 &]; rest = Select[fs, Count[#[[1]], q_ /; q != 0] > 1 &];
   Which[Length[rest] <= 1, monoForms[bv, mono, rest, poly, sg coef],
    Length[Union[Flatten[Position[#[[1]], 0] & /@ rest]]] > 1, With[{tl = Table[If[Length[t[[2]]] <= 1, monoForms[bv, mono, t[[2]], poly, sg coef t[[1]]],
         multiTerms[bv, mono, t[[2]], poly, sg coef t[[1]], Union[Flatten[Position[#[[1]], 0] & /@ t[[2]]]]]], {t, pfZeros[rest]}]},
      If[MemberQ[tl, None], None, Join @@ tl]],
    True, multiTerms[bv, mono, rest, poly, sg coef, Union[Flatten[Position[#[[1]], 0] & /@ rest]]]]];
(* x110m: forms vanishing at different vertices: 1/(A^a B^b) = (1/(A + B)) (1/(A^(a-1) B^b) + 1/(A^a B^(b-1))); A + B > 0 on the closed simplex.
   Repeated until the remaining forms with a zero share it.  pfAB: <|{m, a', b'} -> count|> for 1/(A^a B^b) = Sum count (A+B)^-m A^-a' B^-b'. *)
pfAB[a_, b_] := pfAB[a, b] = If[a == 0 || b == 0, <|{0, a, b} -> 1|>,
   Merge[{KeyMap[# + {1, 0, 0} &, pfAB[a - 1, b]], KeyMap[# + {1, 0, 0} &, pfAB[a, b - 1]]}, Total]];
pfZeros[fs_List] := Module[{zp = Flatten[Position[#[[1]], 0]] & /@ fs, pr},
   pr = SelectFirst[Subsets[Range[Length[fs]], {2}], Length[zp[[#[[1]]]]] == 1 && Length[zp[[#[[2]]]]] == 1 && zp[[#[[1]]]] != zp[[#[[2]]]] &, None];
   If[pr === None, Return[{{1, fs}}, Module]];
   With[{A = fs[[pr[[1]]]], B = fs[[pr[[2]]]], oth = Delete[fs, List /@ pr]},
    Flatten[KeyValueMap[Function[{key, cnt}, {cnt #[[1]], #[[2]]} & /@ pfZeros[Join[oth,
          If[key[[1]] > 0, {{A[[1]] + B[[1]], key[[1]]}}, {}], If[key[[2]] > 0, {{A[[1]], key[[2]]}}, {}], If[key[[3]] > 0, {{B[[1]], key[[3]]}}, {}]]]],
      pfAB[A[[2]], B[[2]]]], 1]]];
multiTerms[bv_, mono_, rest_, poly_, coef_, z0_] := Module[{shift = ConstantArray[0, 3], fac = 1, out},
   Do[With[{f = First[FirstPosition[mm[[1]], q_ /; q != 0, {0}, {1}, Heads -> False]]}, shift[[f]] -= mm[[2]]; fac *= mm[[1, f]]^-mm[[2]]], {mm, mono}];
   out = Table[With[{Bw = bv + r[[1]] + shift}, {r[[2]] fac coef, {"mf", Bw, rest, If[z0 === {}, 0, z0[[1]]]}}],
     {r, CoefficientRules[poly, {z1, z2, z3}]}];   (* x110p: any endpoint powers (eps_expansion_three_fold.m) *)
   If[MemberQ[out, None], AppendTo[whyNone, "several forms: endpoint powers"]; None, out]];
sunSpec[tr_, pre0_, ac_] := Module[{num = Select[tr, #[[3]] < 0 &], den = Select[tr, #[[3]] > 0 &], cr, n, cc, sgn = 1, im,
    bw = 2 - eps - ac, gcut = Gamma[Total[ac] - 4 + 2 eps]/Times @@ (Gamma /@ ac), sb = 6 - 3 eps - Total[ac]},
   If[Length[den] > 2 || (Length[den] == 2 && tfTwo =!= True), Return[multiSpec[2 - ac, Table[{treeC[t[[1]], t[[2]]], t[[3]]}, {t, den}],
       Expand[Product[(treeC[t[[1]], t[[2]]] . {z1, z2, z3})^(-t[[3]]), {t, num}]], pre0 gcut], Module]];
   If[Length[den] == 2, With[{tf = twoForm[2 - ac, treeC[den[[1, 1]], den[[1, 2]]], den[[1, 3]], treeC[den[[2, 1]], den[[2, 2]]], den[[2, 3]],
        Expand[Product[(treeC[t[[1]], t[[2]]] . {z1, z2, z3})^(-t[[3]]), {t, num}]], pre0 gcut]}, Return[If[MemberQ[tf, None], None, tf], Module]]];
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
     If[cc[[pr[[1]]]] != cc[[pr[[2]]]], With[{tf = If[tfTwo === True, twoForm[{1, 1, 1}, ReplacePart[{1, 1, 1}, m -> 0], 1, cc, n,
          Expand[Product[(treeC[t[[1]], t[[2]]] . {z1, z2, z3})^(-t[[3]]), {t, num}]], pre0 Gamma[eps] Gamma[2 eps]/Gamma[1 + eps]],
          multiSpec[{1, 1, 1}, {{ReplacePart[{1, 1, 1}, m -> 0], 1}, {cc, n}},
          Expand[Product[(treeC[t[[1]], t[[2]]] . {z1, z2, z3})^(-t[[3]]), {t, num}]], pre0 Gamma[eps] Gamma[2 eps]/Gamma[1 + eps]]]},
        Return[If[MemberQ[tf, None], None, tf], Module]]];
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
       Length[hd] == 3 && AllTrue[hd[[All, 3]], # == 1 &], With[{r = triSpec[idx, iA, iB, hd, tr]}, If[AssociationQ[r], AppendTo[out, r],
          With[{r3 = tri3Spec[idx, iA, iB, hd, tr]}, If[AssociationQ[r3], AppendTo[out, r3]]]]],
       Length[hd] == 3 && AllTrue[hd[[All, 3]], # > 0 &], With[{r3 = tri3Spec[idx, iA, iB, hd, tr]}, If[AssociationQ[r3], AppendTo[out, r3]]],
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
specNum[sp_, e0_] := Total[Function[tm, N[tm[[1]] /. eps -> e0, 20] Which[tm[[2]] === None, 1,
     tm[[2, 1]] === "mf", With[{Bw = tm[[2, 2]], fs = tm[[2, 3]], zz = {uu, (1 - uu) x, (1 - uu) (1 - x)}},
      Quiet[NIntegrate[Evaluate[((1 - uu) Product[zz[[i]]^(Bw[[i]] - 1 - eps), {i, 3}] Product[(f[[1]] . zz)^(-f[[2]]), {f, fs}]) /. eps -> e0],
        {uu, 0, 1}, {x, 0, 1}, WorkingPrecision -> 20, PrecisionGoal -> 10, MaxRecursion -> 30]]],
     tm[[2, 1]] === "t3", Indeterminate,
     tm[[2, 1]] === "2f", With[{o = tm[[2, 2]], i = tm[[2, 3]]}, Quiet[NIntegrate[Evaluate[(uu^o[[1]] (1 - uu)^o[[2]] o[[3]] x^i[[1]] (1 - x)^(i[[2]] + i[[3]] eps) i[[4]] *
          Product[(1 - x/f[[1]])^(f[[2]] eps), {f, i[[5]]}]) /. eps -> e0], {uu, 0, 1}, {x, 0, 1}, WorkingPrecision -> 20, PrecisionGoal -> 10, MaxRecursion -> 30]]],
     True, With[{eu = tm[[2]]},
      Quiet[NIntegrate[Evaluate[(x^(eu[[1]] + eu[[2]] eps) (1 - x)^(eu[[3]] + eu[[4]] eps) eu[[5]] Product[(1 - x/f[[1]])^(f[[2]] eps), {f, eu[[6]]}]) /. eps -> e0],
        {x, 0, 1}, WorkingPrecision -> 25, PrecisionGoal -> 12, MaxRecursion -> 40]]]]] /@ sp["terms"]];
(* eps-series (orders .. K) of R_m |sp|^(lam eps) sp^k (rhs of a region row, units of the cut sunrise), exact: G1[w] = G(w;1) *)
specRhs[sp_, lam_, k_, spv_, K_] := Module[{nrm},
   nrm = Sin[Pi sp["aexp"]]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k;
   Expand[Total[Function[tm, With[{isum = Which[tm[[2]] === None, 1,
         tm[[2, 1]] === "mf", With[{kin = Max[0, K - lowOrdS[nrm tm[[1]]]]}, With[{es = multiFoldSeries[tm[[2, 2]], tm[[2, 3]], kin, tm[[2, 4]]]},
            Sum[Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, es[[j]]]] eps^(j - 5), {j, Length[es]}] /. G1c -> G1]],
         tm[[2, 1]] === "t3", With[{kin = Max[0, K - lowOrdS[nrm tm[[1]]]]}, With[{es = t3Series[tm[[2, 2]], tm[[2, 3]], tm[[2, 4]], tm[[2, 5]], tm[[2, 6]], tm[[2, 7]], tm[[2, 8]], kin]},
            Sum[Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, es[[j]]]] eps^(j - 3), {j, Length[es]}]]],
         tm[[2, 1]] === "2f", With[{kin = Max[0, K - lowOrdS[nrm tm[[1]]]]}, With[{es = twoFoldSeries[tm[[2, 2]], tm[[2, 3]], kin]},
            Sum[Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, es[[j]]]] eps^(j - 1), {j, Length[es]}] /. G1c -> G1]],
         True, With[{eu = tm[[2]]},
           With[{es = eulerSeries[eu[[1]], eu[[2]], eu[[3]], eu[[4]], eu[[5]], eu[[6]], Max[0, K - lowOrdS[nrm tm[[1]]]]]},
            Sum[Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, es[[j]]]] eps^(j - 3), {j, Length[es]}]]]]},
        Normal[Series[nrm tm[[1]] isum, {eps, 0, K}]]]] /@ sp["terms"]]]];
lowOrdS[ex_] := Module[{s = Series[ex, {eps, 0, 2}]}, If[Head[s] === SeriesData, s[[4]]/s[[6]], 0]];
