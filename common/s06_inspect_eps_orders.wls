(* s06 step 2m (diagnostic, R36): in canonical form A = ep S with S ep-independent, every nonzero entry of A is exactly
   of order ep^1. With M_i -> ep^k_i M_i the order of entry ij becomes k_i - k_j + ord_ij.
   (1) Solve k_i - k_j + ord_ij == 1 for all nonzero entries; if impossible, minimize the total excess subject to >= 1
       (integer linear optimization) and print the entries that stay above order 1.
   (2) For that k: classify each nonzero entry of S = A/ep as ep-independent, g(ep) h(kin), or mixed, by exact evaluation
       at two rational points where sqrt(P) is rational (RationalizeRoots parametrization); print g(ep) and mixed entries.
   Input: assemble_ffb.m. Output: inspect_eps_orders_ffb.txt *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result"; vars = {s, t, w};
An = Get[FileNameJoin[{out, "assemble_ffb.m"}]]["A"]; n = Length[An[[1]]];
blocks = Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"]; blk[i_] := First@Select[blocks, MemberQ[#, i] &];
lo[e_] := If[e === 0, Infinity, With[{x = Together[e]}, Exponent[Numerator[x], ep, Min] - Exponent[Denominator[x], ep, Min]]];
ord = Table[Min[lo /@ An[[All, i, j]]], {i, n}, {j, n}];
nz = Select[Flatten[Table[{i, j}, {i, n}, {j, n}], 1], ord[[#[[1]], #[[2]]]] =!= Infinity &];
f = OpenWrite[FileNameJoin[{out, "inspect_eps_orders_ffb.txt"}], PageWidth -> 250]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
eq = FindInstance[Join[(kk[#[[1]]] - kk[#[[2]]] + ord[[#[[1]], #[[2]]]] == 1) & /@ nz, {kk[1] == 0}], Table[kk[i], {i, n}], Integers];
pr["TOOL exact order-1 normalization exists: ", eq =!= {}];
kvec = If[eq =!= {}, Table[kk[i], {i, n}] /. First[eq],
   Module[{ex, res}, ex = Total[(kk[#[[1]]] - kk[#[[2]]] + ord[[#[[1]], #[[2]]]] - 1) & /@ nz];
     res = Minimize[{ex, Join[(kk[#[[1]]] - kk[#[[2]]] + ord[[#[[1]], #[[2]]]] >= 1) & /@ nz, {kk[1] == 0}, Table[-10 <= kk[i] <= 10, {i, n}]]}, Table[kk[i], {i, n}], Integers];
     pr["TOOL minimal total excess: ", res[[1]]]; Table[kk[i], {i, n}] /. res[[2]]]];
w2["k_i: ", ToString[kvec]];
excess = Select[nz, kvec[[#[[1]]]] - kvec[[#[[2]]]] + ord[[#[[1]], #[[2]]]] > 1 &];
pr["TOOL entries above order 1: ", Length[excess]];
w2["entries above order 1 (i, j, order, blocks):"];
Do[w2["  ", ToString[{e[[1]], e[[2]], kvec[[e[[1]]]] - kvec[[e[[2]]]] + ord[[e[[1]], e[[2]]]], blk[e[[1]]], blk[e[[2]]]}]], {e, excess}];
par = First[Get[FileNameJoin[{out, "roots.m"}]]["parametrizations"][[1, 2]]] /. t[i_Integer] :> Symbol["y" <> ToString[i]];
kin = Function[yy, Thread[vars -> (vars /. par /. Thread[{y1, y2, y3} -> yy])]] /@ {{7/5, 3/11, 2/9}, {5/3, -4/7, 3/13}};
Sm = Table[ep^(kvec[[i]] - kvec[[j]] - 1) An[[v, i, j]], {v, 3}, {i, n}, {j, n}];
cls = <|"indep" -> 0, "factor" -> 0, "mixed" -> 0|>; gs = {}; mixed = {};
Do[With[{e = Sm[[v, i, j]]}, If[e =!= 0,
    With[{e1 = Together[e /. kin[[1]]], e2 = Together[e /. kin[[2]]]},
      Which[FreeQ[{e1, e2}, ep], cls["indep"]++,
        FreeQ[Together[e1/e2], ep], cls["factor"]++; AppendTo[gs, {i, j, Factor[e1/(e1 /. ep -> 1)]}],
        True, cls["mixed"]++; AppendTo[mixed, {vars[[v]], i, j}]]]]], {v, 3}, {i, n}, {j, n}];
pr["TOOL classes of S entries: ", cls];
w2["\nS entries g(ep) h(kin): distinct g per (i,j):"]; Do[w2["  [", ToString[g[[1]]], ",", ToString[g[[2]]], "] ", ToString[InputForm[g[[3]]]]], {g, DeleteDuplicates[gs]}];
w2["\nmixed entries (variable, i, j, blocks) and the entry at the first point as a function of ep:"];
Do[w2["  ", ToString[{m[[1]], m[[2]], m[[3]], blk[m[[2]]], blk[m[[3]]]}], ": ", ToString[InputForm[Factor[Together[Sm[[Position[vars, m[[1]]][[1, 1]], m[[2]], m[[3]]]] /. kin[[1]]]]]]], {m, Take[mixed, UpTo[40]]}];
Close[f]; pr["DONE inspect eps orders"];
