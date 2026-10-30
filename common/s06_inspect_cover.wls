(* s06 diagnostic: how many families must be processed so that every distinct master (FeynCalc integral mappings of
   s06_distinct_masters.wls) has its differential equation computed at least once? Greedy weighted set cover: repeatedly
   take the family with the most not-yet-covered distinct masters per master it carries (cost ~ its size).
   Run: math -script common/s06_inspect_cover.wls   Output: s06_result/cover.m (chosen families in order), log. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
dmast = Get[FileNameJoin[{out, "distinct_masters.m"}]];
res = <||>;
Do[
  Module[{map = dmast[kind]["Mappings"], rules, uniq, rep, byFam, fams, covered = {}, chosen = {}, gain, best, sizes},
    rules = Dispatch[map[[1]]]; uniq = map[[2]];
    rep[g_] := With[{r = g /. rules}, First[Cases[{r}, _GLI, Infinity], g]];     (* representative integral *)
    allM = Flatten[{map[[1]][[All, 1]], uniq}] // DeleteDuplicates;
    byFam = GroupBy[allM, #[[1]] &];                                          (* family id -> its masters *)
    fams = Keys[byFam]; sizes = Length /@ byFam;
    repsOf = AssociationMap[DeleteDuplicates[rep /@ byFam[#]] &, fams];
    pr["TOOL ", kind, ": families ", Length[fams], ", masters summed ", Total[sizes], ", distinct ", Length[uniq],
      ", representatives reached ", Length[DeleteDuplicates[Flatten[Values[repsOf]]]]];
    While[Length[covered] < Length[uniq] && Length[chosen] < Length[fams],
      gain = AssociationMap[Length[Complement[repsOf[#], covered]] / sizes[#] &, Complement[fams, chosen]];
      best = First[Keys[TakeLargest[gain, 1]]];
      If[gain[best] == 0, Break[]];
      AppendTo[chosen, best]; covered = Union[covered, repsOf[best]]];
    pr["TOOL ", kind, ": families needed to cover all distinct masters ", Length[chosen], " of ", Length[fams],
      "; masters processed ", Total[sizes /@ chosen], " instead of ", Total[sizes], "; covered ", Length[covered], " of ", Length[uniq]];
    res[kind] = <|"chosen" -> (ToString /@ chosen), "masters_processed" -> Total[sizes /@ chosen], "masters_all" -> Total[sizes]|>],
  {kind, {"RR", "RV"}}];
Put[res, FileNameJoin[{out, "cover.m"}]];
pr["DONE inspect cover"];
