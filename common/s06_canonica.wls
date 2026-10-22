(* s06 step 2j: canonical form of the full rr129 system (d-factorizing basis) with CANONICA 1.0.3 (c753f6d,
   arXiv:1705.06252), which works on all variables at once with rational transformations built from the alphabet.
   The system is rational in s, t, w except that the corner integral of sector {7..11} needs sqrt(P),
   P = (1-w)^2 - 4 s t (s06_eps_structure: -1/2 dlog P); in the RationalizeRoots variables y1, y2, y3 (s06_roots.wls)
   P is a square, so the system is rewritten there: A_y = sum_x A_x dx/dy (chain rule).
   Gates: CheckIntegrability (input), CheckEpsForm (output). *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/CANONICA/src/CANONICA.m"];
dm = Get[FileNameJoin[{out, "de_matrix_ffb.m"}]]; A = dm["A"]; vars = dm["vars"];
par = First[Get[FileNameJoin[{out, "roots.m"}]]["parametrizations"][[1, 2]]] /. t[i_Integer] :> Symbol["y" <> ToString[i]];
yv = {y1, y2, y3};
pr["TOOL change of variables: ", InputForm[par]];
Ay = Table[Map[Together, Sum[(A[[i]] /. par) D[vars[[i]] /. par, yv[[j]]], {i, 3}], {2}] /. ep -> eps, {j, 3}];
gate["P_is_square_in_y", With[{f = FactorSquareFreeList[Together[((1 - w)^2 - 4 s t) /. par]]}, AllTrue[f, FreeQ[#[[1]], y1 | y2 | y3] || EvenQ[#[[2]]] &]]];
gate["integrability_in_y", CheckIntegrability[Ay, yv]];
alphabet = ExtractIrreducibles[Ay];
pr["TOOL alphabet in y (", Length[alphabet], "): ", InputForm[alphabet]];
sb = SectorBoundariesFromDE[Ay];
pr["TOOL sector boundaries (", Length[sb], "): ", sb];
$ComputeParallel = True; $NParallelKernels = ToExpression[Environment["NSLOTS"]];
res = RecursivelyTransformSectors[Ay, yv, sb, {1, Length[sb]}, VerbosityLevel -> 3];
gate["eps_form_all_variables", CheckEpsForm[res[[2]], yv, alphabet]];
Put[<|"variables" -> yv, "change" -> par, "alphabet" -> alphabet, "sectors" -> sb, "result" -> res, "gates" -> gates|>, FileNameJoin[{out, "canonica_ffb.m"}]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE canonica"];
