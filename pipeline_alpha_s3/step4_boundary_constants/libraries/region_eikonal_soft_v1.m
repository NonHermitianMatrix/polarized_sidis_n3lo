(* x111_eikspec (2026-12-06, notes item 171): exact eps-dependence of the eikonal threshold regions lambda = -3, -4 from the recipes of
   x111_eikrec.py (allch_e_local/eik_recipes_*.txt).  Needs G0, pw, specLin (regions_leading_power.m, x110p_regspec.m).
   Measure d^dl/(i pi^(d/2)) per loop, E = -mom^2 - i0, K_m = (-1)^Sum[a] Int Prod E^-a (as x109).
   One soft loop with quadratic (-l^2)^-a0 and lines (Delta_i - 2 v_i.l)^-a_i (Schwinger, Gaussian, alpha_i = alpha_3 u_i):
     J = Gamma(d/2-a0) Gamma(A)/(Gamma(a0) Prod Gamma(a_i)) (Delta_3 - i0)^-A Int du1 du2 u1^(a1-1) u2^(a2-1) (w(u) - i0)^c,
     c = a0 - d/2, A = a1 + a2 + b + 2 a0 - d, w = A12 u1 u2 + B u1 + C u2 (A12 = 2 v1.v2, B = 2 v1.v3, C = 2 v2.v3, v3 = -X, Delta_3 = -s23);
     u-integral = (A12-i0)^(-a1-a2-c) (B-i0)^(a2+c) (C-i0)^(a1+c) Gamma(-a2-c) Gamma(a1+a2+c) Gamma(-a1-c)/Gamma(-c)
     (u2 first: Int u^(a-1) (alpha u + beta)^c = alpha^-a beta^(a+c) B(a,-a-c) with alpha, beta in the closed lower half plane).
     One eikonal direction only: scaleless (no facet).
   S1 (lambda = -3): soft cut momentum l, the other two cut lines a bubble collinear to X with momentum X - l -> Delta-line (-s23 + 2 X.l)^(d/2 - a_z - a_o);
     light-cone fraction z of the line a_z: density Gamma(a_z+a_o-d/2)/(Gamma(a_z)Gamma(a_o)) z^(d/2-a_z-1) (1-z)^(d/2-a_o-1); trees E(z) = e0 + e1 z.
   N3 (lambda = -4, x111b): l1, l2 soft, coupled only by Delta-lines on l1 + l2: inner J over l1 = C (-s - 2 v3.l2 - i0)^-A1, then J over l2.
   S0 (lambda = -2, x111c): one soft loop (J) times a hard one-loop bubble (-Q^2 - i0)^(d/2-a-b); the hard loop sees X lightlike.
   N1 (lambda = -4): soft l_x, l_y, K = l_x + l_y; inner Int (-l_x^2)^-ax (-l_y^2)^-ay (-2 v.l_x)^-c
     = Gamma(ax+ay-d/2) Gamma(d/2-ay) Gamma(d/2-ax-c)/(Gamma(ax)Gamma(ay)Gamma(d-ax-ay-c)) (-K^2)^(d/2-ax-ay) (-2 v.K)^-c; outer J in K. *)
Xm = {1, 1, -1}; dM[a_, b_] := a . G0 . b; d2 = 2 - eps; dd = 4 - 2 eps;
eikDirs[l_List] := Module[{out = {}, cf},   (* {{v, a}, ...} -> one entry per direction, positive multiples merged: {v, a_total, factor} *)
   cf[w_, v_] := With[{c = (w . v)/(v . v)}, If[c > 0 && w == c v, c, None]];
   Do[With[{j = SelectFirst[Range[Length[out]], cf[e[[1]], out[[#, 1]]] =!= None &, None]},
      If[j === None, AppendTo[out, {e[[1]], e[[2]], 1}],
       With[{c = cf[e[[1]], out[[j, 1]]]}, out[[j, 2]] += e[[2]]; out[[j, 3]] *= c^-e[[2]]]]], {e, l}];
   Select[out, #[[2]] =!= 0 &]];
Jform[a0_, dirs_, b_] := Jform[a0, dirs, -Xm, b];
Jform[a0_, dirs_, v3_, b_] := Module[{v1 = dirs[[1, 1]], a1 = dirs[[1, 2]], v2 = dirs[[2, 1]], a2 = dirs[[2, 2]], c = a0 - d2, A, A12, B, C},
   A = a1 + a2 + b + 2 a0 - dd; A12 = 2 dM[v1, v2]; B = 2 dM[v1, v3]; C = 2 dM[v2, v3];
   {A, dirs[[1, 3]] dirs[[2, 3]] Gamma[d2 - a0] Gamma[A]/(Gamma[a0] Gamma[a1] Gamma[a2] Gamma[b]) pw[A12, -a1 - a2 - c] pw[B, a2 + c] pw[C, a1 + c] *
     Gamma[-a2 - c] Gamma[a1 + a2 + c] Gamma[-a1 - c]/Gamma[-c]}];
eikWhy = {};
eikTerm[rec_] := Module[{hard = Times @@ (#[[1]]^-#[[2]] & /@ rec["hard"]), dirs, AJ, b},
   Switch[rec["type"],
    "S1", Module[{az = rec["col"][[1]], ao = rec["col"][[2]], ea, eb, R = 1, pre = 1, ok = True},
      dirs = eikDirs[Flatten[Table[{f[[1]] e[[1]], f[[2]]}, {e, rec["eik"]}, {f, e[[2]]}], 1]];
      If[Length[dirs] != 2, AppendTo[eikWhy, "S1: " <> ToString[Length[dirs]] <> " eikonal directions"]; Return[None, Module]];
      b = az + ao - d2 + rec["xpow"]; AJ = Jform[rec["a0"], dirs, b];
      ea = 1 - az; eb = 1 - ao;
      Do[With[{r = specLin[t[[1]], t[[2]], -t[[3]]]}, If[t[[3]] > 0 && t[[1]] (t[[1]] + t[[2]]) < 0, ok = False]; ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]]],
       {t, rec["col"][[3]]}];
      If[! ok, AppendTo[eikWhy, "S1: tree vanishes inside (0,1)"]; Return[None, Module]];
      {-AJ[[1]], {rec["sign"] hard Gamma[az + ao - d2]/(Gamma[az] Gamma[ao]) pre AJ[[2]], {ea, -1, eb, -1, Together[R], {}}}}],
    "N1", Module[{ax = rec["inner"][[1]], ay = rec["inner"][[2]], vin = rec["inner"][[3]], cin = rec["inner"][[4]], Iin},
      Iin = Gamma[ax + ay - d2] Gamma[d2 - ay] Gamma[d2 - ax - cin]/(Gamma[ax] Gamma[ay] Gamma[dd - ax - ay - cin]);
      dirs = eikDirs[Join[If[cin =!= 0, {{vin, cin}}, {}], rec["eik"]]];
      If[Length[dirs] != 2, AppendTo[eikWhy, "N1: " <> ToString[Length[dirs]] <> " eikonal directions"]; Return[None, Module]];
      AJ = Jform[ax + ay - d2, dirs, rec["xpow"]];
      {-AJ[[1]], {rec["sign"] hard Iin AJ[[2]], None}}],
    "S1g", Module[{az = rec["col"][[1]], ao = rec["col"][[2]], ea, eb, R = 1, pre = 1, ok = True},   (* x111b: bubble along n, soft lines with any Delta-line direction *)
      dirs = eikDirs[rec["eik"]];
      If[Length[dirs] != 2, AppendTo[eikWhy, "S1g: " <> ToString[Length[dirs]] <> " eikonal directions"]; Return[None, Module]];
      AJ = Jform[rec["a0"], dirs, rec["v3"], rec["b"]];
      ea = 1 - az; eb = 1 - ao;
      Do[With[{r = specLin[t[[1]], t[[2]], -t[[3]]]}, If[t[[3]] > 0 && t[[1]] (t[[1]] + t[[2]]) < 0, ok = False]; ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]]],
       {t, rec["col"][[3]]}];
      If[! ok, AppendTo[eikWhy, "S1g: tree vanishes inside (0,1)"]; Return[None, Module]];
      {-AJ[[1]], {rec["sign"] hard Gamma[az + ao - d2]/(Gamma[az] Gamma[ao]) pre AJ[[2]], {ea, -1, eb, -1, Together[R], {}}}}],
    "N1g", Module[{ax = rec["inner"][[1]], ay = rec["inner"][[2]], vin = rec["inner"][[3]], cin = rec["inner"][[4]], Iin},
      Iin = Gamma[ax + ay - d2] Gamma[d2 - ay] Gamma[d2 - ax - cin]/(Gamma[ax] Gamma[ay] Gamma[dd - ax - ay - cin]);
      dirs = eikDirs[Join[If[cin =!= 0, {{vin, cin}}, {}], rec["eik"]]];
      If[Length[dirs] != 2, AppendTo[eikWhy, "N1g: " <> ToString[Length[dirs]] <> " eikonal directions"]; Return[None, Module]];
      AJ = Jform[ax + ay - d2 + rec["kq"], dirs, rec["v3"], rec["b"]];
      {-AJ[[1]], {rec["sign"] hard Iin AJ[[2]], None}}],
    "N3", Module[{d1 = eikDirs[rec["eik1"]], d2 = eikDirs[rec["eik2"]], AJ1, AJ2},   (* iterated: inner J over l1 gives (-s - 2 v3.l2 - i0)^-A1 *)
      If[Length[d1] != 2 || Length[d2] != 2, AppendTo[eikWhy, "N3: eikonal directions " <> ToString[{Length[d1], Length[d2]}]]; Return[None, Module]];
      AJ1 = Jform[rec["a1"], d1, rec["v3"], rec["bc"]]; AJ2 = Jform[rec["a2"], d2, rec["v3"], AJ1[[1]] + rec["b2"]];
      {-AJ2[[1]], {rec["sign"] hard AJ1[[2]] AJ2[[2]], None}}],
    "S0", Module[{a = rec["bub"][[1]], b = rec["bub"][[2]], mQ2 = rec["bub"][[3]], Ib},   (* x111c, lambda = -2: soft J x hard bubble (-Q^2 - i0)^(d/2-a-b) *)
      dirs = eikDirs[rec["eik"]];
      If[Length[dirs] != 2, AppendTo[eikWhy, "S0: " <> ToString[Length[dirs]] <> " eikonal directions"]; Return[None, Module]];
      Ib = Gamma[a + b - d2] Gamma[d2 - a] Gamma[d2 - b]/(Gamma[a] Gamma[b] Gamma[dd - a - b]) pw[mQ2, d2 - a - b];
      AJ = Jform[rec["a0"], dirs, rec["v3"], rec["b"]];
      {-AJ[[1]], {rec["sign"] hard Ib AJ[[2]], None}}],
    _, None]];
(* specs of one master from its recipe list (several facets at the same (lam, k) add) *)
eikSpec[recs_List] := eikSpec[recs, recs[[1, "lam"]], recs[[1, "k"]]];
eikSpec[recs_List, lam_, k_] := Module[{ts = eikTerm /@ recs},
   If[MemberQ[ts, None], Return[None, Module]];
   If[! AllTrue[ts, Simplify[#[[1]] - (lam eps + k)] === 0 &],
    AppendTo[eikWhy, "aexp " <> ToString[InputForm[ts[[All, 1]]]] <> " != lam eps + k"]; Return[None, Module]];
   <|"cls" -> ToString[lam], "aexp" -> lam eps + k, "terms" -> ts[[All, 2]]|>];
(* recipes of a family: <|m -> {ixString, lam, k, recs}, ...|> as a list of rules m -> {spec...} *)
eikSpecsFam[fam_, file_] := Module[{ls = Select[StringSplit[#, " ", 7] & /@ Import[file, "Lines"], Length[#] == 7 && #[[1]] === "EIK" && #[[2]] === fam &]},
   GroupBy[Table[ToExpression[l[[3]]] -> {l[[4]], eikSpec[ToExpression[l[[7]]], ToExpression[l[[5]]], ToExpression[l[[6]]]]}, {l, ls}], First -> Last]];
