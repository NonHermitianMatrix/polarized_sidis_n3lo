(* s06 diagnostic: ep-only denominator factors of the DE before (de_matrix_kira.m) and after (de_matrix.m) the basis
   repair, with the number of entries containing each, and the factorization of the coefficient of every replaced
   master in its new integral. Run: FAMILY=<family> math -script common/s06_inspect_epden.wls *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
Do[With[{dm = Get[FileNameJoin[{out, f}]]},
    Module[{A = dm["A"], ep, facs},
      ep = First@Cases[A, x_Symbol /; SymbolName[x] === "ep", Infinity, 1];
      facs = Flatten[Select[FactorList[Denominator[#]], FreeQ[#[[1]], Alternatives @@ dm["vars"]] && !FreeQ[#[[1]], ep] &] & /@ Flatten[A], 1];
      pr["TOOL ", f, ": ep-only denominator factors {factor, max power, entries}: ",
        InputForm[{#[[1, 1]], Max[#[[All, 2]]], Length[#]} & /@ GatherBy[facs, First]]];
      If[KeyExistsQ[dm, "replacements"],
        Do[pr["TOOL replacement at ", r[[1]], " by ", r[[2]], ": coefficient on the replaced master = ", InputForm[Factor[r[[3, r[[1]]]]]]],
          {r, dm["replacements"]}]]]],
  {f, {"de_matrix_kira.m", "de_matrix.m"}}];
pr["DONE inspect epden"];
