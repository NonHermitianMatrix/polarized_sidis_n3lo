(* s06 step 4a (PLAN §12): list of the distinct sectors of all RR and RV families, the units of the per-sector route.
   Input: s06_result/distinct_masters.m (FeynCalc FCLoopFindIntegralMappings of all family masters, s06 step 1): the
   representative masters; a sector = (representative family, propagators with positive power), as in
   s06_sector_inventory.wls. Per sector: id (RR0001.., RV0001.., ordered by number of lines, then family), kind, family,
   lines (propagator numbers), Kira sector string (leftmost digit = propagator 1, as top_level_sectors), masters (index
   lists), number of families in which the sector occurs through the mappings.
   Gates: counts equal sector_inventory (RR 1177/1626, RV 470/615); the positive positions of every master = its lines.
   Output: s06_result/sec/sector_list.m, sector_list.json (same records), sector_list.txt (one line per sector) *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
dm = Get[FileNameJoin[{out, "distinct_masters.m"}]];
inv = Get[FileNameJoin[{out, "sector_inventory.m"}]];
sec[g_] := {g[[1]], Flatten[Position[g[[2]], _?Positive]]};
list = {};
Do[Module[{rules = dm[kind]["Mappings"][[1]], reps = dm[kind]["Mappings"][[2]], bySec, fams, recs},
    bySec = GroupBy[reps, sec];
    fams = GroupBy[Join[{sec[#[[2]]], #[[1, 1]]} & /@ rules, {sec[#], #[[1]]} & /@ reps], First -> Last, Length@*DeleteDuplicates];
    recs = SortBy[KeyValueMap[<|"kind" -> kind, "family" -> ToString[#1[[1]]], "lines" -> #1[[2]],
        "sector" -> "b" <> StringJoin[ToString /@ Table[If[MemberQ[#1[[2]], j], 1, 0], {j, Length[#2[[1, 2]]]}]],
        "masters" -> Sort[#2[[All, 2]]], "nFamilies" -> Lookup[fams, Key[#1], 1]|> &, bySec], {Length[#["lines"]], #["family"], #["sector"]} &];
    recs = MapIndexed[Prepend[#1, "id" -> kind <> IntegerString[#2[[1]], 10, 4]] &, recs];
    gate[kind <> "_counts_match_inventory", Length[recs] === inv[kind]["distinct_sectors"] && Total[Length[#["masters"]] & /@ recs] === inv[kind]["distinct_masters"]];
    gate[kind <> "_master_positions_equal_lines", AllTrue[recs, Function[r, AllTrue[r["masters"], Flatten[Position[#, _?Positive]] === r["lines"] &]]]];
    list = Join[list, recs]], {kind, {"RR", "RV"}}];
Put[list, FileNameJoin[{out, "sec", "sector_list.m"}]];
Export[FileNameJoin[{out, "sec", "sector_list.json"}], list, "RawJSON"];   (* the same records for the shell/python steps *)
Export[FileNameJoin[{out, "sec", "sector_list.txt"}], StringRiffle[(#["id"] <> " " <> #["family"] <> " " <> #["sector"] <> " masters=" <> ToString[Length[#["masters"]]] <>
    " families=" <> ToString[#["nFamilies"]]) & /@ list, "\n"], "Text"];
pr["TOOL sectors ", Length[list], "; masters per sector ", Sort[Normal[Counts[Length[#["masters"]] & /@ list]]], "; representative families ", Length[DeleteDuplicates[#["family"] & /@ list]]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE sector list"];
