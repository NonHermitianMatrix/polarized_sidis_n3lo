(* s06 step 4d (PLAN §12): classification of all sectors with a passing maximal-cut DE, from the DE itself: masters on the
   cut, letters (irreducible denominator factors free of ep), and the square roots the normalization needs = letters with a
   half-integer coefficient in the exact d log fit of tr A|ep=0 (s06_sector_charts.wl halfLetters). Classes: one master /
   multi no root / one root / two or more roots; the canonicalization status (CANON line of sector_de.log) is attached.
   Run: math -script common/s06_sector_classify.wls   Output: s06_result/sec/classify.m, classify.txt *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
R = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result/sec";
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_sector_charts.wl"];
ids = ReadList[FileNameJoin[{R, "sector_ids.txt"}], String];
ep = Symbol["ep"];
okDE[id_] := FileExistsQ[FileNameJoin[{R, id, "de_matrix.m"}]] && AnyTrue[{"matrix.log", "fixbasis.log"},
    FileExistsQ[FileNameJoin[{R, id, #}]] && StringContainsQ[Import[FileNameJoin[{R, id, #}], "Text"], "\nALLCHECKS PASS"] &];
canonStatus[id_] := With[{f = FileNameJoin[{R, id, "sector_de.log"}]}, If[!FileExistsQ[f], "none",
    With[{c = StringCases[Import[f, "Text"], "CANON " ~~ id ~~ " " ~~ st : ("ok" | "noRationalT" | "deferred" | "FAIL") :> st]}, If[c === {}, "none", Last[c]]]]];
rows = Table[If[!okDE[id], {id, "noDE", 0, 0, {}, canonStatus[id]},
    Module[{dm = Get[FileNameJoin[{R, id, "de_matrix.m"}]], a, vs, n, lets, h},
      a = dm["A"]; vs = dm["vars"]; n = Length[dm["masters"]];
      lets = DeleteDuplicates@Select[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[a]], !FreeQ[#, Alternatives @@ vs] && FreeQ[#, ep] &];
      h = If[n === 1, With[{f = dlogCoeffs[Table[trEps0[a, v, ep], {v, Length[vs]}], vs]}, If[f === $Failed, $Failed, Select[f, !IntegerQ[#[[2]]] &][[All, 1]]]],
        TimeConstrained[halfLetters[a, vs, ep], 60, $Aborted]];
      {id, Which[!ListQ[h], "trA0notDlog", n === 1, "oneMaster", h === {}, "multiNoRoot", Length[h] === 1, "oneRoot", True, "twoRoots"],
        n, Length[lets], If[ListQ[h], h, {}], canonStatus[id]}]], {id, ids}];
Put[rows, FileNameJoin[{R, "classify.m"}]];
Export[FileNameJoin[{R, "classify.txt"}], StringRiffle[StringRiffle[ToString /@ {#[[1]], #[[2]], #[[3]], #[[4]], InputForm[#[[5]]], #[[6]]}, " | "] & /@ rows, "\n"], "Text"];
pr["TOOL classes: ", Sort[Normal[Counts[rows[[All, 2]]]]]];
pr["TOOL class x canon status: ", Sort[Normal[Counts[rows[[All, {2, 6}]]]]]];
pr["TOOL radicands (one-root class): ", Sort[Normal[Counts[Flatten[Select[rows, #[[2]] === "oneRoot" &][[All, 5]]]]]]];
pr["TOOL radicand pairs (two-roots class): ", Sort[Normal[Counts[Sort /@ Select[rows, #[[2]] === "twoRoots" &][[All, 5]]]]]];
pr["DONE sector classify"];
