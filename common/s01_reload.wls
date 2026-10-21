(* s01 gate 4: every channel's final s15_result.wl reloads with the documented schema. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
$FeynCalcStartupMessages = False; Needs["FeynCalc`"];
pol = Environment["S01_REF"];
files = <|"Hqq" -> "Hqq", "Hqg" -> "Hqg", "Hgq" -> "Hgq", "Hgg" -> "misc", "Hqqbar" -> "Hqqbar", "Hqqprime" -> "Hqqprime"|>;
keys = {"Fhats", "NLOResponse", "SpinLabels", "PhotonLabels", "LODeltaResponse"};
ok = Table[
  Module[{r = Quiet@Check[Get[FileNameJoin[{pol, files[ch], "s15_result", "s15_result.wl"}]], $Failed], dims, good},
   good = AssociationQ[r] && SubsetQ[Keys[r], keys];
   dims = If[good, Union@Flatten[Table[Dimensions[r["NLOResponse"][s][d]], {s, Keys[r["NLOResponse"]]}, {d, Keys[r["NLOResponse"][s]]}], 1], {}];
   good = good && dims === {{9, 4, 4}};
   pr["TOOL ", ch, " keys=", If[AssociationQ[r], Length[Keys[r]], "fail"], " NLOResponse dims=", dims];
   pr["GATE reload_", ch, If[good, " PASS", " FAIL"]]; good], {ch, Keys[files]}];
pr["GATE reload_all", If[And @@ ok, " PASS", " FAIL"]];
