(* s06 diagnostic: can CANONICA's (rational) diagonal step succeed on the sectors handed over by Lee? For every such
   block and direction, the eps^0 block matrix (after s06_assemble.wls) and the discriminant of its characteristic
   polynomial: if it is not a perfect square of a rational function, the eigenvalues involve a square root and no
   rational transformation brings the block to eps form (the ansatz ladder cannot succeed).
   Run: FAMILY=<family> [S06_SUB=<sub>] math -script common/s06_inspect_canblocks.wls *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
An = Get[FileNameJoin[{out, "assemble.m"}]]["A"]; vars = Get[FileNameJoin[{out, "eps0.m"}]]["vars"];
can = Get[FileNameJoin[{out, "lee.m"}]]["failed"];
ep = First@Cases[An, x_Symbol /; SymbolName[x] === "ep", Infinity, 1];
squareQ[e_] := With[{q = Together[e]}, AllTrue[Join[FactorSquareFreeList[Numerator[q]], FactorSquareFreeList[Denominator[q]]], FreeQ[#[[1]], _Symbol] || EvenQ[#[[2]]] &]];
Do[Do[With[{m = Map[Together, An[[v, ii, ii]] /. ep -> 0, {2}]},
     If[m === ConstantArray[0, Dimensions[m]], pr["BLOCK ", ii, " d/d", vars[[v]], ": eps^0 part zero"],
       With[{cp = CharacteristicPolynomial[m, \[Lambda]]}, With[{disc = Factor[Discriminant[cp, \[Lambda]]]},
         pr["BLOCK ", ii, " d/d", vars[[v]], ": char. polynomial discriminant square: ", squareQ[disc],
           If[squareQ[disc], "", "  disc = " <> ToString[InputForm[disc]]]]]]]], {v, 3}], {ii, can}];
pr["DONE inspect canblocks"];
