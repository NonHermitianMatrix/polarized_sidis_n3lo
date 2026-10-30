(* s06 check: two DE matrix files of the same family and basis are identical: same masters, same variables, and
   Together[a - b] === 0 for every entry. Run: DE_A=<file> DE_B=<file> math -script common/s06_compare_de.wls *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
a = Get[Environment["DE_A"]]; b = Get[Environment["DE_B"]];
pr["TOOL A: ", Environment["DE_A"], "\nTOOL B: ", Environment["DE_B"]];
same = a["masters"] === b["masters"] && a["vars"] === b["vars"] && Dimensions[a["A"]] === Dimensions[b["A"]];
pr["GATE same_masters_vars_dims ", If[same, "PASS", "FAIL"]];
If[same,
  diff = Count[Flatten[MapThread[Together[#1 - #2] === 0 &, {a["A"], b["A"]}, 3]], False];
  pr["TOOL entries differing: ", diff, " of ", Times @@ Dimensions[a["A"]]];
  pr["GATE entries_identical ", If[diff === 0, "PASS", "FAIL"]];
  pr[If[diff === 0, "ALLCHECKS PASS", "ALLCHECKS FAIL"]],
  pr["ALLCHECKS FAIL"]];
pr["DONE compare de"];
