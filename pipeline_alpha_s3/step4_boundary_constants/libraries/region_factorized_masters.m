(* x111_factspec (2026-12-07, notes item 174).  Load after x110p_regspec.m and x111_pairspec.m.
   Factorized masters: every line lies on one of two loop directions (no line carries both loop momenta), so
   K = (-1)^Sum[a] I_A I_B with one-loop I_A, I_B.  A one-loop integral with an X-pair (lines l + C, l + C - X) has exactly two regions at
   s23 -> 0: hard (X^2 = 0, lambda_L = 0) and collinear (lambda_L = -1); a one-loop soft region has at most one eikonal direction besides
   the Delta-line and is scaleless.  Hence  lambda = -2: coll_A coll_B;  lambda = -1: coll_A hard_B + hard_A coll_B (lowest k only).
   coll (as class -1 of x110p without hard part): Gamma(a+b-2+eps)/(Gamma(a)Gamma(b)) Int_0^1 x^(1-a-eps) (1-x)^(1-b-eps) Prod_trees E(x)^-n.
   hard, momenta C_i at X^2 = 0, E_ij = -(C_i - C_j)^2:
     bubble  Gb[a1,a2] (E - i0)^(2-eps-a1-a2);
     triangle (unit powers)  Gamma(1+eps)Gamma(-eps)Gamma(1-eps)/(eps Gamma(1-2eps)) (E_A^-eps - E_B^-eps)/(E_B - E_A)  (one lightlike leg),
       Gamma(1+eps)Gamma(1-eps)^2/(eps^2 Gamma(1-2eps)) E^(-1-eps)  (two lightlike legs);
     box (unit powers) with two OPPOSITE lightlike edges P1P2, P3P4 (0m, 1m, 2me): Feynman-pair them (a on P1P2, b on P3P4; bubble (2,2));
       -P^2 is bilinear, = S (1-a)(1-b) + M (1-a) b + E23 a (1-b) + T a b  (S = E13, T = E24, M = E14); the b-integral gives, with beta = 1 - a,
       Box = Gamma(1+eps)Gamma(-eps)^2/Gamma(-2eps) Int_0^1 dbeta [(E23 + (S-E23) beta - i0)^(-1-eps) - (T + (M-T) beta - i0)^(-1-eps)]
             / ((T - E23) + (M - S - T + E23) beta);
       used when the denominator has no zero on [0,1] and neither form changes sign inside (first such labelling of the 24).
   Term {pre, {"prod", eu1, eu2}} = pre Int eu1 Int eu2 (specRhs/specNum below). *)
DownValues[regionSpecsBase] = DownValues[regionSpecs] /. regionSpecs -> regionSpecsBase;
DownValues[specRhsBase] = DownValues[specRhs] /. specRhs -> specRhsBase;
DownValues[specNumBase] = DownValues[specNum] /. specNum -> specNumBase;
Clear[regionSpecs, specRhs, specNum];
lineSgn[v_] := Sign[First[DeleteCases[v, 0]]];
factQ[lines_, idx_] := Module[{nz = Select[Range[Length[idx]], idx[[#]] != 0 &]},
   If[AnyTrue[nz, lines[[#, 1]] == {0, 0} &], Return[False, Module]];
   Length[Union[(lineSgn[#] #) & /@ lines[[nz, 1]]]] == 2];
regionSpecs[lines_, idx_List] := If[factQ[lines, idx], factSpecs[lines, idx], regionSpecsBase[lines, idx]];
(* collinear factor of one loop: mem = {{C', a}, ...}; {pre, eu, aexp} | None (no pair) | $Failed *)
collOne[mem_] := Module[{prs = Select[Tuples[Range[Length[mem]], 2], #[[1]] != #[[2]] && mem[[#[[2]], 1]] - mem[[#[[1]], 1]] == cX &], iA, iB, aA, aB,
    ea, eb, R = 1, pre, ok = True},
   Which[prs === {}, Return[None, Module], Length[prs] > 1, AppendTo[whyNone, "factorized: several X-pairs on one loop"]; Return[$Failed, Module]];
   {iA, iB} = prs[[1]]; aA = mem[[iA, 2]]; aB = mem[[iB, 2]];
   If[aA <= 0 || aB <= 0, AppendTo[whyNone, "factorized: numerator on the X-pair"]; Return[$Failed, Module]];
   ea = 1 - aA; eb = 1 - aB; pre = Gamma[aA + aB - 2 + eps]/(Gamma[aA] Gamma[aB]);
   Do[With[{C = mem[[i, 1]] - mem[[iA, 1]], n = mem[[i, 2]]}, With[{e0 = -sq[C, 0], e1 = -sq[C, -1] + sq[C, 0]}, With[{r = specLin[e0, e1, -n]},
       If[(e0 == 0 && e1 == 0) || (n > 0 && e0 (e0 + e1) < 0), ok = False]; ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]]]]],
    {i, DeleteCases[Range[Length[mem]], iA | iB]}];
   If[! ok, AppendTo[whyNone, "factorized: collinear tree vanishes inside (0,1)"]; Return[$Failed, Module]];
   {pre, {ea, -1, eb, -1, Together[R], {}}, 2 - eps - aA - aB}];
(* (e0 + e1 x - i0)^(-1-eps) as {coef, {ea, eal, eb, ebe}, R, facs} *)
linPow[e0_, e1_] := Which[e0 == 0 && e1 == 0, $Failed,
   e0 == 0, {pw[e1, -1 - eps], {-1, -1, 0, 0}, 1, {}},
   e0 + e1 == 0, {pw[e0, -1 - eps], {0, 0, -1, -1}, 1, {}},
   e0 (e0 + e1) < 0, $Failed,
   e1 == 0, {pw[e0, -1 - eps], {0, 0, 0, 0}, 1, {}},
   True, {pw[e0, -1 - eps], {0, 0, 0, 0}, 1/(1 + e1 x/e0), {{-e0/e1, -1}}}];
hardBox[Cs_] := Module[{res = $Failed},
   Do[With[{P = Cs[[pm]]}, With[{Ef = Function[{i, j}, -sq[P[[i]] - P[[j]], 0]]},
      If[Ef[1, 2] == 0 && Ef[3, 4] == 0, Module[{S = Ef[1, 3], T = Ef[2, 4], M = Ef[1, 4], E23 = Ef[2, 3], d0, d1, l1, l2},
        d0 = T - E23; d1 = M - S - T + E23; l1 = linPow[E23, S - E23]; l2 = linPow[T, M - T];
        If[d0 != 0 && d0 (d0 + d1) > 0 && l1 =!= $Failed && l2 =!= $Failed,
         res = Table[With[{l = {l1, l2}[[q]]}, {{1, -1}[[q]] Gamma[1 + eps] Gamma[-eps]^2/Gamma[-2 eps] l[[1]]/d0,
             Join[l[[2]], {Together[l[[3]]/(1 + d1 x/d0)], l[[4]]}]}], {q, 2}]; Break[]]]]]], {pm, Permutations[Range[4]]}];
   res];
(* hard factor of one loop at X^2 = 0: list of {coef, eu | None} ({} = scaleless), or $Failed *)
hardOne[mem_] := Module[{Cs = mem[[All, 1]], as = mem[[All, 2]], Ef},
   Ef[i_, j_] := -sq[Cs[[i]] - Cs[[j]], 0];
   Which[AnyTrue[as, # <= 0 &], AppendTo[whyNone, "factorized: numerator in the hard loop"]; $Failed,
    Length[mem] == 1, {},
    Length[mem] == 2, If[Ef[1, 2] == 0, {}, {{Gb[as[[1]], as[[2]], eps] pw[Ef[1, 2], 2 - eps - as[[1]] - as[[2]]], None}}],
    ! AllTrue[as, # == 1 &], AppendTo[whyNone, "factorized: hard " <> ToString[Length[mem]] <> "-point with higher powers"]; $Failed,
    Length[mem] == 3, With[{ev = {Ef[1, 2], Ef[1, 3], Ef[2, 3]}}, With[{nzv = DeleteCases[ev, 0]},
      Which[nzv === {}, {},
       Length[nzv] == 1, {{Gamma[1 + eps] Gamma[1 - eps]^2/(eps^2 Gamma[1 - 2 eps]) pw[nzv[[1]], -1 - eps], None}},
       Length[nzv] == 2, With[{c3 = Gamma[1 + eps] Gamma[-eps] Gamma[1 - eps]/(eps Gamma[1 - 2 eps])},
        If[nzv[[1]] == nzv[[2]], {{c3 eps pw[nzv[[1]], -1 - eps], None}},
         {{c3 (pw[nzv[[1]], -eps] - pw[nzv[[2]], -eps])/(nzv[[2]] - nzv[[1]]), None}}]],
       True, AppendTo[whyNone, "factorized: three-mass hard triangle"]; $Failed]]],
    Length[mem] == 4, With[{b = hardBox[Cs]}, If[b === $Failed, AppendTo[whyNone, "factorized: hard box without opposite lightlike edges"]]; b],
    True, AppendTo[whyNone, "factorized: hard " <> ToString[Length[mem]] <> "-point"]; $Failed]];
factSpecs[lines_, idx_List] := Module[{nz = Select[Range[Length[idx]], idx[[#]] != 0 &], ds, mem, co, hd, sg = (-1)^Total[idx], out = {}, c1 = {}, kmin},
   whyNone = {};
   ds = Union[(lineSgn[#] #) & /@ lines[[nz, 1]]];
   mem = Table[Table[{lineSgn[lines[[i, 1]]] lines[[i, 2]], idx[[i]]}, {i, Select[nz, lineSgn[lines[[#, 1]]] lines[[#, 1]] == v &]}], {v, ds}];
   co = collOne /@ mem; hd = hardOne /@ mem;
   If[ListQ[co[[1]]] && ListQ[co[[2]]] && co[[1]] =!= $Failed && co[[2]] =!= $Failed,
    AppendTo[out, <|"cls" -> "-2", "aexp" -> co[[1, 3]] + co[[2, 3]], "terms" -> {{sg co[[1, 1]] co[[2, 1]], {"prod", co[[1, 2]], co[[2, 2]]}}}|>]];
   Do[With[{c = co[[L]], h = hd[[3 - L]]}, If[ListQ[c] && h =!= {},
      AppendTo[c1, {Round[(c[[3]] + eps) /. eps -> 0], If[h === $Failed, $Failed,
         Table[If[t[[2]] === None, {sg c[[1]] t[[1]], c[[2]]}, {sg c[[1]] t[[1]], {"prod", c[[2]], t[[2]]}}], {t, h}]], c[[3]]}]]], {L, 2}];
   If[c1 =!= {}, kmin = Min[c1[[All, 1]]]; With[{lo = Select[c1, #[[1]] == kmin &]},
      If[MemberQ[lo[[All, 2]], $Failed], AppendTo[whyNone, "factorized: class -1 hard part refused"],
       AppendTo[out, <|"cls" -> "-1", "aexp" -> lo[[1, 3]], "terms" -> Join @@ lo[[All, 2]]|>]]]];
   out];
(* "prod" terms *)
euEx[eu_, Kq_] := With[{es = eulerSeries[eu[[1]], eu[[2]], eu[[3]], eu[[4]], eu[[5]], eu[[6]], Kq]},
   Sum[Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, es[[j]]]] eps^(j - 3), {j, Length[es]}]];
prodQ[tm_] := ListQ[tm[[2]]] && tm[[2, 1]] === "prod";
specRhs[sp_, lam_, k_, spv_, K_] := With[{pt = Select[sp["terms"], prodQ], ot = Select[sp["terms"], ! prodQ[#] &]},
   If[pt === {}, specRhsBase[sp, lam, k, spv, K],
    Module[{nrm = Sin[Pi sp["aexp"]]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k},
     Expand[If[ot === {}, 0, specRhsBase[Append[sp, "terms" -> ot], lam, k, spv, K]] +
       Total[Function[tm, With[{kin = Max[0, K - lowOrdS[nrm tm[[1]]]]},
           Normal[Series[nrm tm[[1]] Expand[Times @@ (euEx[#, kin + 2] & /@ Rest[tm[[2]]])], {eps, 0, K}]]]] /@ pt]]]]];
euNum[eu_, e0_] := Quiet[NIntegrate[Evaluate[(x^(eu[[1]] + eu[[2]] eps) (1 - x)^(eu[[3]] + eu[[4]] eps) eu[[5]] Product[(1 - x/f[[1]])^(f[[2]] eps), {f, eu[[6]]}]) /. eps -> e0],
    {x, 0, 1}, WorkingPrecision -> 25, PrecisionGoal -> 12, MaxRecursion -> 40]];
specNum[sp_, e0_] := With[{pt = Select[sp["terms"], prodQ], ot = Select[sp["terms"], ! prodQ[#] &]},
   If[ot === {}, 0, specNumBase[Append[sp, "terms" -> ot], e0]] + Total[(N[#[[1]] /. eps -> e0, 20] Times @@ (euNum[#, e0] & /@ Rest[#[[2]]])) & /@ pt]];
