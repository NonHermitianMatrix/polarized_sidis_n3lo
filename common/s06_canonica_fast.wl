(* s06_canonica_fast.wl: faster exact linear solve inside CANONICA 1.0.3 (Get after CANONICA.m).
   CANONICA's ansatz equations (diagonal step CalcNextTn via SolveLinearPart -> EliminateLinearEqns, off-diagonal step
   CalcNextDn) are linear equations over Q in the ansatz parameters; its LinearSystemSolver eliminates them by a
   FixedPoint of single-variable Solve calls plus ForwardSolve, one variable group at a time (rv126 sector 15 and rr154
   S1 sector 10: > 30 min in "Solving equations at order eps^0"). Here the same system is solved exactly by sparseSolve
   (peeling of single-unknown equations, then RowReduce per connected block; v3's single RowReduce of the whole matrix
   filled in densely: rr154 S1 sector 10 reached 125 GB); returned in LinearSystemSolver's format {rules}, pivot variables in
   terms of the free ones (free = later in the variable order, as Solve). Every solution is verified exactly by
   substitution into all equations; on any non-linear equation, parameter outside vars, or failed verification the
   original solver is used. SolveLinearPart (which first runs CANONICA's per-equation LinearTest) gets the same fast
   path for all-linear systems, and for bilinear ones its linear equations are solved fast first (fastSlpSplit). Same
   solution sets, so CANONICA's results are unchanged. *)
Begin["CANONICA`Private`"];
If[DownValues[lssOrig] === {}, DownValues[lssOrig] = DownValues[LinearSystemSolver] /. LinearSystemSolver -> lssOrig];
fastLssStats = <|"fast" -> 0, "fallback" -> 0, "time" -> 0.|>;
(* exact solve of M.x + c = 0 (M sparse over Q) without dense fill-in: (1) repeatedly peel equations with a single
   unknown left (x_j = -c_i/M_ij), moving the fixed columns into c; a row left without unknowns but with c_i != 0 means
   no solution; (2) split the rest into connected blocks of the equation-unknown graph; (3) RowReduce each block
   (pivot unknowns in terms of the block's free ones, as Solve; a pivot in the constant column means no solution).
   Returns {rules, consistent, number of blocks, largest block size}. *)
sparseSolve[m0_SparseArray, c0_List, vs_List] := Module[{m = m0, c = c0, n = Length[vs], nr = Length[c0], fixed = <||>, nnzRow, single, pos,
    vals, cols, rows, g, comps, rules = {}, ok = True, rr, ar, p},
    While[True,
      nnzRow = Total[Unitize[m], {2}];
      If[AnyTrue[Pick[c, Normal[nnzRow], 0], # =!= 0 &], ok = False; Break[]];
      single = Flatten[Position[Normal[nnzRow], 1]];
      If[single === {}, Break[]];
      pos = Most[ArrayRules[m[[single]]]];                       (* {{k, j} -> M_ij} for the single rows *)
      vals = Association[Reverse[(#[[1, 2]] -> -c[[single[[#[[1, 1]]]]]]/#[[2]]) & /@ pos]];   (* one value per unknown;
                                                                    conflicting rows are left with c != 0 and no unknowns *)
      cols = Keys[vals];
      c = Normal[c + m[[All, cols]] . Values[vals]];
      Do[fixed[j] = vals[j], {j, cols}];
      m = m . SparseArray[Table[{j, j} -> 1, {j, Complement[Range[n], Keys[fixed]]}], {n, n}];   (* drop fixed columns *)
      ];
    If[!ok, Return[{{}, False, 0, 0}]];
    rules = KeyValueMap[vs[[#1]] -> #2 &, fixed];
    rows = Flatten[Position[Normal[Total[Unitize[m], {2}]], _?Positive]];
    If[rows === {}, Return[{rules, True, 0, 0}]];
    g = Graph[UndirectedEdge[#[[1]], nr + #[[2]]] & /@ m["NonzeroPositions"]];   (* vertices: rows 1..nr, unknowns nr + j *)
    comps = ConnectedComponents[g];
    Do[With[{rs = Sort@Select[cp, # <= nr &], cs = Sort[Select[cp, # > nr &] - nr]},
        rr = RowReduce[Join[m[[rs, cs]], SparseArray[Transpose[{-c[[rs]]}]], 2]];
        Do[ar = Most[ArrayRules[rr[[r]]]];
          If[ar === {}, Break[]];
          p = Min[ar[[All, 1, 1]]];
          If[p > Length[cs], ok = False; Break[]];
          AppendTo[rules, vs[[cs[[p]]]] -> rr[[r, Length[cs] + 1]] - Sum[If[q[[1, 1]] <= Length[cs] && q[[1, 1]] =!= p, q[[2]] vs[[cs[[q[[1, 1]]]]]], 0], {q, ar}]],
          {r, Length[rr]}]];
      If[!ok, Break[]], {cp, comps}];
    {rules, ok, Length[comps], Max[Length /@ comps]}];
fastCore[eqs_List, vars_List] := Module[{t0 = AbsoluteTime[], t1, t2, lhs, vs, ca, n, rules = {}, ok = True, res, nComp, maxComp},
    If[!FreeQ[eqs, False], Return[{}]];
    lhs = DeleteCases[Expand[(#[[1]] - #[[2]]) & /@ DeleteCases[eqs, True]], 0];
    If[lhs === {}, Return[{{}}]];
    With[{vl = AssociationThread[Variables[lhs] -> True]}, vs = Select[vars, KeyExistsQ[vl, #] &];
      If[Length[vs] =!= Length[vl], vs = $Failed]];
    If[vs === $Failed || (ca = CoefficientArrays[lhs, vs]; Length[ca] > 2),
      WriteString["stdout", "FASTLSS not linear or parameters (", Length[lhs], " equations, ", Round[AbsoluteTime[] - t0, 0.1], " s)\n"]; Return[$Failed]];
    n = Length[vs]; t1 = AbsoluteTime[];
    {rules, ok, nComp, maxComp} = sparseSolve[ca[[2]], Normal[ca[[1]]], vs]; t2 = AbsoluteTime[];
    If[!ok, fastLssStats["time"] += AbsoluteTime[] - t0; Return[{}]];
    res = If[AllTrue[Expand[lhs /. Dispatch[rules]], # === 0 &], {rules},
      WriteString["stdout", "FASTLSS verification failed\n"]; $Failed];
    fastLssStats["time"] += AbsoluteTime[] - t0;
    WriteString["stdout", "FASTLSS ", Length[lhs], " equations, ", n, " unknowns, rank ", Length[rules], ", ", Round[AbsoluteTime[] - t0, 0.1], " s (setup ", Round[t1 - t0, 0.1], ", sparse solve ", Round[t2 - t1, 0.1], "; ", nComp, " blocks after peeling, largest ", maxComp, ")\n"];
    res];
(* LinearSystemSolver replacement: the fast core, else the original *)
fastLss[eqs_List, vars_List] := With[{r = fastCore[eqs, vars]},
    If[r === $Failed, fastLssStats["fallback"]++; lssOrig[eqs, vars, 0], fastLssStats["fast"]++; r]];
(* SolveLinearPart replacement: CANONICA first classifies every equation by LinearTest (FactorList of every monomial,
   distributed to the subkernels), then eliminates; for an all-linear system the fast core solves it directly and
   returns SolveLinearPart's format {{rules}, {}} (no non-linear equations left); otherwise the original *)
If[DownValues[slpOrig] === {}, DownValues[slpOrig] = DownValues[SolveLinearPart] /. SolveLinearPart -> slpOrig];
fastSlp[equations_List] := Module[{vs = Variables[DeleteCases[equations, True] /. Equal -> List], r},
    vs = Join[Select[vs, Head[#] === \[Beta] &], Select[vs, Head[#] =!= \[Beta] &]];
    r = fastCore[equations, vs];
    Which[r === {}, fastLssStats["fast"]++; {}, r =!= $Failed, fastLssStats["fast"]++; {r, {}},
      True, fastLssStats["fallback"]++; fastSlpSplit[equations, vs]]];
(* non-linear (bilinear alpha*beta) systems: the linear equations by the fast core, substituted into the others, which
   (fewer, simpler) go to CANONICA's own SolveLinearPart; solutions composed. Polynomial degree > 2 or parameters:
   the original on everything *)
fastSlpSplit[equations_List, vs_List] := Module[{t0 = AbsoluteTime[], eqs, lhs, ca, nl, lin, r, rest, r2},
    eqs = DeleteCases[equations, True]; If[!FreeQ[eqs, False], Return[{}]];
    lhs = DeleteCases[Expand[(#[[1]] - #[[2]]) & /@ eqs], 0];
    ca = Quiet@CoefficientArrays[lhs, vs];
    If[!ListQ[ca] || Length[ca] =!= 3, WriteString["stdout", "FASTSLP original solver (degree > 2 or parameters)\n"]; Return[slpOrig[equations]]];
    nl = Union[ca[[3]]["NonzeroPositions"][[All, 1]]];
    lin = Delete[lhs, List /@ nl];
    r = If[lin === {}, {{}}, fastCore[Thread[lin == 0], vs]];
    If[r === {}, Return[{}]];
    If[r === $Failed, Return[slpOrig[equations]]];
    rest = DeleteCases[Expand[lhs[[nl]] /. Dispatch[r[[1]]]], 0];
    WriteString["stdout", "FASTSLP ", Length[lin], " linear equations solved fast, ", Length[rest], " non-linear left for CANONICA (",
      Round[AbsoluteTime[] - t0, 0.1], " s)\n"];
    If[rest === {}, Return[{r, {}}]];
    If[AnyTrue[rest, NumericQ], Return[{}]];
    r2 = slpOrig[Thread[rest == 0]];
    If[r2 === {}, Return[{}]];
    {{Join[Expand[r[[1]] /. Dispatch[r2[[1, 1]]]], r2[[1, 1]]]}, r2[[2]]}];
(* load-time self-test on a small system with free parameters and a dependent row: install only if the solution sets
   (both entry points) agree with the original solvers' (exact zero on substitution and the same rank, hence the same affine solution
   space), and an inconsistent variant gives {} (no solution) *)
Module[{v = Array[\[Beta][0, 1, #, 1] &, 5], e1, e2, a, b, c},
  e1 = {v[[1]] + 2 v[[2]] - v[[3]] == 0, v[[2]] - v[[4]] == 1, 2 v[[1]] + 4 v[[2]] - 2 v[[3]] == 0, v[[5]] + v[[1]] == 3};
  e2 = Append[e1, v[[1]] + 2 v[[2]] - v[[3]] == 1];
  a = fastLss[e1, v]; b = lssOrig[e1, v, 0];
  c = {Length[a] === 1 && Length[b] === 1, Length[a] === 1 && AllTrue[Expand[((#[[1]] - #[[2]]) & /@ e1) /. Dispatch[a[[1]]]], # === 0 &],
    Length[a] === 1 && Length[b] === 1 && Length[a[[1]]] === Length[b[[1]]], fastLss[e2, v] === {},
    With[{x = fastSlp[e1], y = slpOrig[e1]}, Length[x] === 2 && x[[2]] === {} && Length[y] === 2 && Length[x[[1, 1]]] === Length[y[[1, 1]]] &&
      AllTrue[Expand[((#[[1]] - #[[2]]) & /@ e1) /. Dispatch[x[[1, 1]]]], # === 0 &]], fastSlp[e2] === {},
    (* peeling: single-unknown equations, a chain, and a conflicting pair *)
    With[{e4 = {v[[1]] == 2, v[[1]] + v[[2]] == 3, v[[3]] - v[[4]] == 0, v[[5]] == 1, 3 v[[2]] - v[[5]] == 2}},
      With[{x = fastLss[e4, v]}, Length[x] === 1 && Length[x[[1]]] === 4 && AllTrue[Expand[((#[[1]] - #[[2]]) & /@ e4) /. Dispatch[x[[1]]]], # === 0 &]]],
    fastLss[{v[[1]] == 2, v[[1]] == 3, v[[2]] + v[[3]] == 1}, v] === {},
    (* bilinear case: every solution of the returned system ({rules} plus the remaining non-linear equations) must solve
       e3; decided exactly by Resolve *)
    With[{e3 = Append[e1, \[Alpha][1, 1, 1] v[[4]] - v[[5]] == 0]}, With[{x = fastSlp[e3]}, Length[x] === 2 &&
      With[{res = Expand[((#[[1]] - #[[2]]) & /@ e3) /. Dispatch[x[[1, 1]]]], fv = Union[Variables[x[[2]] /. Equal -> List], Variables[x[[1, 1, All, 2]]]]},
        TrueQ[Resolve[ForAll[Evaluate[Union[fv, Variables[res]]], Implies[And @@ x[[2]], And @@ Thread[res == 0]]], Reals]]]]]};
  If[And @@ c,
    LinearSystemSolver[eqs_List, vars_List, 0] := fastLss[eqs, vars]; SolveLinearPart[equations_List] := fastSlp[equations]; WriteString["stdout", "FASTLSS self-test PASS: installed\n"],
    WriteString["stdout", "FASTLSS self-test FAIL ", c, ": CANONICA's own solver kept (", InputForm[{a, b, fastLss[e2, v], lssOrig[e2, v, 0]}], ")\n"]]];
End[];
