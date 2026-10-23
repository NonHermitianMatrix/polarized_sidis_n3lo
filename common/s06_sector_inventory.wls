(* s06 step 3a: sector structure of the (3,2) RR and RV masters, to measure how much work a per-sector pipeline reuses.
   Input: s06_result/distinct_masters.m (FeynCalc FCLoopFindIntegralMappings of all family masters, s06 step 1).
   A sector = (family, set of propagators with positive power). For each kind: number of distinct sectors (sectors of the
   representative masters), masters per sector (histogram), number of families in which each distinct sector occurs
   (through the mappings), and the number of (sector, sub-sector) pairs among distinct sectors of the same family.
   Output: s06_result/sector_inventory.json, sector_inventory.txt *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
$FeynCalcStartupMessages = False; Needs["FeynCalc`"];
dm = Get[FileNameJoin[{out, "distinct_masters.m"}]];
sec[g_GLI] := {g[[1]], Flatten[Position[g[[2]], _?Positive]]};
res = Association[];
Do[Module[{map = dm[kind]["Mappings"], rules, reps, repSecs, secMasters, secFams, pairs},
    rules = map[[1]]; reps = map[[2]];
    repSecs = GroupBy[reps, sec];
    secMasters = Length /@ repSecs;
    (* every family master -> its representative; families in which a representative sector occurs *)
    secFams = GroupBy[Join[{sec[#[[2]]], #[[1, 1]]} & /@ rules, {sec[#], #[[1]]} & /@ reps], First -> Last, Length@*DeleteDuplicates];
    pairs = Count[Flatten[Table[If[s1 =!= s2 && s1[[1]] === s2[[1]] && SubsetQ[s1[[2]], s2[[2]]], 1, 0], {s1, Keys[repSecs]}, {s2, Keys[repSecs]}]], 1];
    res[kind] = <|"distinct_masters" -> Length[reps], "distinct_sectors" -> Length[repSecs],
      "masters_per_sector_histogram" -> Sort[Normal[Counts[Values[secMasters]]]], "max_masters_per_sector" -> Max[Values[secMasters]],
      "families_per_sector_histogram" -> Sort[Normal[Counts[Lookup[secFams, Keys[repSecs], 1]]]],
      "sector_subsector_pairs" -> pairs|>;
    pr["TOOL ", kind, ": ", res[kind]]], {kind, {"RR", "RV"}}];
Export[FileNameJoin[{out, "sector_inventory.json"}], Map[Function[r, Association[KeyValueMap[#1 -> If[MatchQ[#2, {___Rule}], Association[ToString[#[[1]]] -> #[[2]] & /@ #2], #2] &, r]]], res], "RawJSON"];
Put[res, FileNameJoin[{out, "sector_inventory.m"}]];
pr["DONE sector inventory"];
