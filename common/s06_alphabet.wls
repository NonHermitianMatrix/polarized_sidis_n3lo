(* s06 step 2a: candidate symbol alphabet of a representative RR and RV family with SOFIA (+ Effortless). *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
r5 = "/u/home/r/rushil/polarized_sidis_n3lo/common/s05_result";
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
$FeynCalcStartupMessages = False; Needs["FeynCalc`"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/sofia/SOFIA.m"];
fam = Get[FileNameJoin[{r5, "families.m"}]];
masters = Import[FileNameJoin[{r5, "masters.json"}], "RawJSON"]["families"];
res = <||>;
Do[
  Module[{cands, pick, topo, gr, ext, edges, nodes, m2, alph, t0},
   cands = Select[masters, #["kind"] === kind && #["denominators"] === 9 &];
   pick = First@MaximalBy[cands, #["masters"] &];
   topo = SelectFirst[fam[kind][[5, 2]], ToString[#[[1]]] === pick["family"] &] /. mcut -> 0;
   gr = FCLoopIntegralToGraph[topo];
   (* external legs: edges starting at a negative vertex; mass^2 from the kinematics *)
   ext = Select[Transpose[gr[[1 ;; 2]]], #[[1, 1]] < 0 &];
   edges = Cases[Transpose[gr[[1 ;; 2]]], {a_ -> b_, {_, mult_, m_}} /; a > 0 && b > 0 :> Table[{{a, b}, 0}, {mult}]] // Flatten[#, 1] &;
   m2 = Simplify[ExpandScalarProduct[SPD[#, #]] /. fam["KinRules"]] & /@ (#[[2]] & /@ ext);
   nodes = MapThread[{#1[[1, 2]], If[#2 === 0, 0, Symbol["M" <> ToString[#1[[1, 2]]]]]} &, {ext, m2}];
   pr["TOOL ", kind, " family=", pick["family"], " masters=", pick["masters"], " internal edges=", Length[edges],
     " external legs=", Length[nodes], " ext mass^2=", InputForm[m2]];
   gate[kind <> "_graph_built", Length[edges] === 9 && Length[nodes] >= 3];
   t0 = AbsoluteTime[];
   alph = TimeConstrained[SOFIA[{edges, nodes}, FindLetters -> True], 3 3600, $TimedOut];
   pr["TOOL ", kind, " SOFIA time=", Round[AbsoluteTime[] - t0], "s even letters=",
     If[ListQ[alph], Length[alph[[1]]], alph], " odd letters=", If[ListQ[alph], Length[alph[[2]]], "-"],
     " square roots=", If[ListQ[alph], Length[alph[[3]]], "-"]];
   gate[kind <> "_alphabet_found", ListQ[alph]];
   res[kind] = <|"family" -> pick["family"], "edges" -> edges, "nodes" -> nodes, "extMass2" -> m2, "alphabet" -> alph|>;
   Put[res, FileNameJoin[{out, "alphabet.m"}]];
   ], {kind, {"RV", "RR"}}];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE s06 step2a"];
