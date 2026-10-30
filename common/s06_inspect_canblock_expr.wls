(* s06 diagnostic (R36): the actual expressions of the diagonal blocks left for CANONICA (lee.m "failed"), from
   assemble.m (the input of s06_offdiag2.wls). Per block: masters, then per direction the coefficient of each eps power
   (factored), and the irreducible denominator factors with their degree in each variable.
   Run: FAMILY=<family> [S06_SUB=<sub>] math -script common/s06_inspect_canblock_expr.wls
   Output: <out>/canblock_expr.txt *)
$HistoryLength = 0;
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
An = Get[FileNameJoin[{out, "assemble.m"}]]["A"]; vars = Get[FileNameJoin[{out, "eps0.m"}]]["vars"];
ms = Get[FileNameJoin[{out, "de_matrix.m"}]]["masters"];
can = Get[FileNameJoin[{out, "lee.m"}]]["failed"];
ep = First@Cases[An, x_Symbol /; SymbolName[x] === "ep", Infinity, 1];
f = OpenWrite[FileNameJoin[{out, "canblock_expr.txt"}], PageWidth -> 300]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
w2["family ", famName, "; variables ", ToString[vars]];
Do[Module[{blk = Map[Together, An[[All, ii, ii]], {3}], pw, dens},
    w2["\n==== block ", ToString[ii], " masters ", ToString[InputForm[ms[[ii]]]]];
    pw = Union@Flatten@Table[With[{x = blk[[v, i, k]]}, If[x === 0, {}, Exponent[Numerator[x], ep, List] - Exponent[Denominator[x], ep]]], {v, 3}, {i, Length[ii]}, {k, Length[ii]}];
    w2["eps powers present (numerator powers minus denominator degree): ", ToString[pw]];
    dens = DeleteDuplicates@Select[Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[blk]], !FreeQ[#, Alternatives @@ vars] &];
    Do[w2["  den factor ", ToString[InputForm[d]], "  degrees ", ToString[Exponent[d, #] & /@ vars], If[FreeQ[d, ep], "", "  (eps-dependent!)"]], {d, dens}];
    Do[w2["A_", ToString[vars[[v]]], " = ", ToString[InputForm[Map[Collect[Factor[#], ep, Factor] &, blk[[v]], {2}]]]], {v, 3}]], {ii, can}];
Close[f]; WriteString["stdout", "DONE inspect canblock expr\n"];
