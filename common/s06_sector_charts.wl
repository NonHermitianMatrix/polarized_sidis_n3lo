(* s06_sector_charts.wl (PLAN §12, decision D19): variable changes that make the square roots of one sector rational, shared
   by s06_sector_lee.wls and s06_sector_canon_multi.wls (Get after the DE is loaded; the eps symbol is passed explicitly).
   Which roots: tr A = d log det(normalization); a letter with a half-integer coefficient in the exact d log fit of
   tr A|eps=0 needs its square root (no rational transformation can exist while one is present, so the original variables
   are then not tried). Charts (Euler substitutions), for a radicand L and a variable v:
     L linear in v:    v from L = (Q + y)^2 if L|v=0 = Q^2 (Q polynomial; keeps the other letters low-degree),
                       else v from L = y^2;
     L quadratic in v: leading coefficient q^2 (perfect square): sqrt(L) = q v + y, linear in v after cancellation;
                       constant term p^2 (perfect square):         sqrt(L) = p + v y,  linear in v after dividing by v.
   Up to two roots in sequence: after each chart the half-integer letters are recomputed in the new variables.
   chartCandidates[A, vars, eps] -> {{A', vars', rules, label}, ...} (A' = the DE in vars'; rules: old variable -> new
   expression, in order of application). *)
chartY[k_] := Symbol["y" <> ToString[k]];
dlogCoeffs[form_, vs_] := Module[{ls, cc, eqs, sol},
   ls = DeleteDuplicates@Select[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ form], !FreeQ[#, Alternatives @@ vs] &];
   If[ls === {}, Return[{}]];
   eqs = Flatten@Table[CoefficientRules[Numerator[Together[form[[v]] - Sum[cc[l] D[ls[[l]], vs[[v]]]/ls[[l]], {l, Length[ls]}]]], vs][[All, 2]], {v, Length[vs]}];
   sol = Solve[Thread[eqs == 0], Table[cc[l], {l, Length[ls]}]];
   If[sol === {}, $Failed, Transpose[{ls, Table[cc[l], {l, Length[ls]}] /. First[sol] /. cc[_] -> 0}]]];
(* eps^0 coefficient of the trace: the trace is formed first (entries of A may have 1/eps poles, e.g. off-diagonal or after
   a non-diagonal eps normalization; substituting eps = 0 entrywise gave ComplexInfinity), then its Laurent coefficient *)
trEps0[a_, v_, e_] := With[{tr = Together[Tr[a[[v]]]]}, Together[SeriesCoefficient[tr, {e, 0, 0}]]];
halfLetters[a_, vs_, e_] := With[{f = dlogCoeffs[Table[trEps0[a, v, e], {v, Length[vs]}], vs]},
   If[f === $Failed, $Failed, Select[f, !IntegerQ[#[[2]]] &][[All, 1]]]];
perfectSquareRoot[p_] := Module[{fl = FactorList[Expand[p]]},
   If[p === 0 || !AllTrue[Rest[fl], EvenQ[#[[2]]] &] || !(NumericQ[fl[[1, 1]]] && fl[[1, 1]] > 0), None,
     Sqrt[fl[[1, 1]]] Times @@ (#[[1]]^(#[[2]]/2) & /@ Rest[fl])]];
chartsFor[L_, vs_, y_] := Flatten[Table[Module[{deg = Exponent[L, v], c0, c1, c2, q, p, sol},
     Which[
       deg === 1, c0 = Expand[L /. v -> 0]; c1 = Coefficient[L, v]; q = perfectSquareRoot[c0];
         Join[If[q =!= None && !FreeQ[q, Alternatives @@ vs], {{v -> Together[(2 q y + y^2)/c1], "Euler(linear)"}}, {}],
           {{v -> Together[(y^2 - c0)/c1], "root(linear)"}}],
       deg === 2, c0 = Expand[L /. v -> 0]; c1 = Coefficient[L, v, 1]; c2 = Coefficient[L, v, 2];
         Join[With[{qq = perfectSquareRoot[c2]}, If[qq === None, {},
             sol = Solve[Expand[L - (qq v + y)^2] == 0, v]; If[Length[sol] == 1, {{v -> Together[v /. sol[[1]]], "Euler(1st kind)"}}, {}]]],
           With[{pp = perfectSquareRoot[c0]}, If[pp === None, {},
             sol = Solve[Expand[Cancel[(L - (pp + v y)^2)/v]] == 0, v]; If[Length[sol] == 1, {{v -> Together[v /. sol[[1]]], "Euler(3rd kind)"}}, {}]]]],
       True, {}]], {v, vs}], 1];
applyChart[a_, vs_, rule_, nv_] := With[{v = rule[[1]], f = rule[[2]], iv = Position[vs, rule[[1]]][[1, 1]]},
   Table[Map[Together, If[x === nv[[iv]], a[[iv]] D[f, x], a[[Position[vs, x][[1, 1]]]] + a[[iv]] D[f, x]] /. v -> f, {2}], {x, nv}]];
chartCandidates[a_, vs_, e_] := Module[{h = halfLetters[a, vs, e], out = {}},
   If[h === {} || h === $Failed, Return[{{a, vs, {}, "original variables"}}]];
   Do[With[{nv = vs /. c[[1, 1]] -> chartY[1]}, Module[{a1 = applyChart[a, vs, c[[1]], nv], h1},
        h1 = halfLetters[a1, nv, e];
        If[h1 === {}, AppendTo[out, {a1, nv, {c[[1]]}, c[[2]] <> " sqrt(" <> ToString[InputForm[L]] <> ")"}],
          If[ListQ[h1], Do[With[{nv2 = nv /. c2[[1, 1]] -> chartY[2]},
                AppendTo[out, {applyChart[a1, nv, c2[[1]], nv2], nv2, {c[[1]], c2[[1]]},
                  c[[2]] <> " sqrt(" <> ToString[InputForm[L]] <> "), then " <> c2[[2]] <> " sqrt(" <> ToString[InputForm[L2]] <> ")"}]],
              {L2, h1}, {c2, chartsFor[L2, nv, chartY[2]]}]]]]], {L, h}, {c, chartsFor[L, vs, chartY[1]]}];
   out];
