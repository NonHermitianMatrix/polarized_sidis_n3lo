(* s06 step 2c-1: square roots that a canonical form of the rr129 system may need, and their rational parametrizations.
   A candidate letter (s06_de_points.wls output) can give a square root when it is quadratic in one variable with a
   discriminant that is not a perfect square; RationalizeRoots (aa31728) parametrizes the root of each such letter. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/rationalizeroots/RationalizeRoots.m"];
vars = {s, t, w};
letters = ToExpression /@ Select[ReadList[FileNameJoin[{out, "de_letters_points.txt"}], String], StringLength[#] > 0 &];
pr["TOOL letters read ", Length[letters]];
nonSquare[d_] := With[{f = FactorSquareFreeList[d]}, AnyTrue[f, OddQ[#[[2]]] && !FreeQ[#[[1]], s | t | w] &]];
rootCand = DeleteDuplicates[Select[letters, Function[l, AnyTrue[vars, Exponent[l, #] === 2 && nonSquare[Discriminant[l, #]] &]]], (#1 + #2 === 0) &];
pr["TOOL letters with a possible square root: ", InputForm[rootCand]];
(* RationalizeRoot[Sqrt[l]] returns substitutions of s, t, w that make l the square of a rational function *)
squareQ[e_] := With[{f = Join[FactorSquareFreeList[Numerator[Together[e]]], FactorSquareFreeList[Denominator[Together[e]]]]},
   AllTrue[f, FreeQ[#[[1]], _Symbol | _[_Integer]] || EvenQ[#[[2]]] &]];
res = Table[Module[{par = RationalizeRoot[Sqrt[l]], ok},
    ok = AllTrue[par, squareQ[l /. #] &];
    pr["TOOL ", InputForm[l], " parametrizations found: ", Length[par], "; first: ", InputForm[First[par, {}]]];
    pr["GATE root_rationalized ", If[Length[par] > 0 && ok, "PASS", "FAIL"]]; {l, par, ok}], {l, rootCand}];
Put[<|"rootLetters" -> rootCand, "parametrizations" -> res|>, FileNameJoin[{out, "roots.m"}]];
pr["DONE roots"];
