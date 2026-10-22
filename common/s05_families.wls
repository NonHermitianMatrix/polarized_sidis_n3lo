(* s05 step B: integral families for (3,2) RR (tree x tree, 3 cuts) and RV (1-loop x tree, 2 cuts). *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
dir = "/u/home/r/rushil/polarized_sidis_n3lo/common/s05_result";
$FeynCalcStartupMessages = False; Needs["FeynCalc`"];
read[f_] := Module[{ls = ReadList[FileNameJoin[{dir, f}], String], out = {}, cur = {}},
  Do[Which[StringStartsQ[l, "D "], cur = {}, StringStartsQ[l, "P "],
     AppendTo[cur, ToExpression[Last[StringSplit[l]]]], l === "E", AppendTo[out, cur]], {l, ls}]; out];
(* kinematics from definitions: symbolic scalar products, solved by Mathematica *)
FCClearScalarProducts[];
SPD[p, p] = 0; SPD[k1, k1] = 0; SPD[q, q] = -Q2; SPD[p, q] = pq; SPD[q, k1] = qk; SPD[p, k1] = pk;
eqs = {ExpandScalarProduct[SPD[p + q, p + q]] == s, ExpandScalarProduct[SPD[q - k1, q - k1]] == t,
   ExpandScalarProduct[SPD[p + q - k1, p + q - k1]] == w};
kin = First@Solve[eqs, {pq, qk, pk}];
gate["kinematics_solved", Length[kin] === 3];
pr["TOOL kinematics ", InputForm[kin]];
FCClearScalarProducts[];
kinRules = {SPD[p, p] -> 0, SPD[k1, k1] -> 0, SPD[q, q] -> -Q2, SPD[p, q] -> (pq /. kin),
   SPD[q, k1] -> (qk /. kin), SPD[p, k1] -> (pk /. kin)};
den[m_] := FAD[m];
cutRR = FAD[{r1, mcut}] FAD[{r2, mcut}] FAD[{p + q - k1 - r1 - r2, mcut}];
cutRV = FAD[{r1, mcut}] FAD[{p + q - k1 - r1, mcut}];
subRR = r3 -> p + q - k1 - r1 - r2; subRV = r2 -> p + q - k1 - r1;
build[dl_, sub_] := Times @@ (den /@ (dl /. sub));
(* RR: pairs of tree diagrams of the same final state *)
rrExpr = Sum[With[{d = read["diagrams_" <> fs <> ".txt"]},
    Sum[c[fs, i, j] build[d[[i]], subRR] build[d[[j]], subRR] cutRR, {i, Length[d]}, {j, i, Length[d]}]],
   {fs, {"RR_ggg", "RR_QQg", "RR_qqg"}}];
(* RV: one-loop diagram x tree diagram of the same final state *)
rvExpr = Sum[With[{dl = read["diagrams_RV_" <> fs <> ".txt"], dt = read["diagrams_T_" <> fs <> ".txt"]},
    Sum[c["RV" <> fs, i, j] build[dl[[i]], subRV] build[dt[[j]], subRV] cutRV, {i, Length[dl]}, {j, Length[dt]}]],
   {fs, {"gg", "QQ", "qq"}}];
pr["TOOL terms RR=", Length[rrExpr], " RV=", Length[rvExpr]];
findFamilies[expr_, lmoms_, name_] := Module[{res, topos, glis, pf, topos2, mapped, final, subs, mapped2, final2, complete, mapped3},
  res = FCLoopFindTopologies[expr, lmoms, FCLoopBasisOverdeterminedQ -> True, Names -> name,
    FinalSubstitutions -> kinRules];
  topos = res[[2]];
  pr["TOOL ", name, " raw topologies=", Length[topos]];
  glis = Cases[res[[1]], _GLI, Infinity] // DeleteDuplicates;
  pf = FCLoopCreatePartialFractioningRules[glis, topos];
  topos2 = DeleteDuplicates[Join[Select[topos, !FCLoopBasisOverdeterminedQ[#] &], pf[[2]]]];
  pr["TOOL ", name, " after partial fractions=", Length[topos2]];
  mapped = FCLoopFindTopologyMappings[topos2];
  final = mapped[[2]];
  pr["TOOL ", name, " after mappings=", Length[final]];
  If[Environment["S05_MODE"] === "fast",
    (* complete first, then map complete families onto each other; Kira handles subsectors *)
    mapped2 = {{}, final}; final2 = final,
    subs = Flatten[FCLoopFindSubtopologies[final]];
    pr["TOOL ", name, " subtopologies generated=", Length[subs]];
    mapped2 = FCLoopFindTopologyMappings[final, PreferredTopologies -> subs];
    final2 = mapped2[[2]];
    pr["TOOL ", name, " after subtopology mappings=", Length[final2]]];
  complete = FCLoopBasisFindCompletion[final2];
  gate[name <> "_bases_complete", And @@ (!FCLoopBasisIncompleteQ[#] & /@ complete)];
  mapped3 = FCLoopFindTopologyMappings[complete];
  pr["TOOL ", name, " final families=", Length[mapped3[[2]]], " sizes=", Tally[Length[#[[2]]] & /@ mapped3[[2]]]];
  {res, pf, mapped, mapped2, mapped3}];
rr = findFamilies[rrExpr, {r1, r2}, "rr"];
rv = findFamilies[rvExpr, {l1, r1}, "rv"];
Put[<|"RR" -> rr, "RV" -> rv, "Kinematics" -> kin, "KinRules" -> kinRules, "Gates" -> gates, "Mode" -> Environment["S05_MODE"]|>,
  FileNameJoin[{dir, If[Environment["S05_MODE"] === "fast", "families_fast.m", "families.m"]}]];
pr["DONE stepB"];
