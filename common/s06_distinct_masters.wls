(* s06 step 1: distinct master integrals across all RR and RV families from s05. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
r5 = "/u/home/r/rushil/polarized_sidis_n3lo/common/s05_result";
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
kdir = "/u/scratch/r/rushil/polarized_sidis_n3lo_work/s05_kira";
$FeynCalcStartupMessages = False; Needs["FeynCalc`"];
fam = Get[FileNameJoin[{r5, "families.m"}]];
kept = Select[Import[FileNameJoin[{r5, "kira_families.json"}], "RawJSON"], Length[#["cut_indices"]] === If[#["kind"] === "RR", 3, 2] &];
res = Association[];
Do[
  Module[{topos, byName, fs, glis, map},
   topos = fam[kind][[5, 2]];                                  (* final families, cut lines marked by mcut *)
   byName = AssociationThread[ToString[#[[1]]] & /@ topos, topos];
   fs = Select[kept, #["kind"] === kind &];
   glis = Flatten@Table[
      With[{lines = Select[ReadList[FileNameJoin[{kdir, kind, f["family"], "results", f["family"], "masters"}], String], StringContainsQ[#, "["] &]},
       GLI[byName[f["family"]][[1]], ToExpression["{" <> StringCases[First[StringSplit[#, "#"]], "[" ~~ x__ ~~ "]" :> x][[1]] <> "}"]] & /@ lines],
      {f, fs}];
   gate[kind <> "_all_masters_parsed", Length[glis] === Total[(Length[Select[ReadList[FileNameJoin[{kdir, kind, #["family"], "results", #["family"], "masters"}], String], StringContainsQ[#, "["] &]] &) /@ fs]];
   map = FCLoopFindIntegralMappings[glis, topos];
   res[kind] = <|"masters_summed" -> Length[glis], "distinct" -> Length[map[[2]]], "Mappings" -> map|>;
   pr["TOOL ", kind, " masters summed=", Length[glis], " distinct=", Length[map[[2]]]];
   ], {kind, {"RR", "RV"}}];
Quiet@CreateDirectory[out];
Put[res, FileNameJoin[{out, "distinct_masters.m"}]];
Export[FileNameJoin[{out, "distinct_masters.json"}], <|"gates" -> gates,
   "counts" -> (KeyDrop[#, "Mappings"] & /@ res)|>, "RawJSON"];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE s06 step1"];
