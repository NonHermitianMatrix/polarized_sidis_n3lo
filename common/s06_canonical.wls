(* s06 step 2c-2: automatic epsilon-form attempt for family rr129 with Libra (54df72bcba84).
   Input: symbolic A_s, A_t, A_w at Q2 = 1 (s06_result/de_matrix.m) and the rationalizing variables of the
   root letter (s06_result/roots.m). Only Libra's scriptable steps are used: ChangeVar, Rookie (balances),
   FactorOut, Transform. Diagonal blocks first; the result records how far the automatic procedure gets. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
dm = Get[FileNameJoin[{out, "de_matrix.m"}]]; A = dm["A"]; vars = dm["vars"]; nm = Length[dm["masters"]];
rt = Get[FileNameJoin[{out, "roots.m"}]];
par = First[rt["parametrizations"][[1, 2]]] /. t[i_Integer] :> Symbol["y" <> ToString[i]];
yv = {y1, y2, y3};
pr["TOOL change of variables ", InputForm[par]];
NewDSystem[ds, Thread[vars -> A]];
ChangeVar[ds, par, yv];
(* independent chain-rule check: A_y = sum_x A_x dx/dy, at a rational point *)
ypt = {y1 -> 7/5, y2 -> 3/11, y3 -> 2/9, ep -> 5/103};
chain = And @@ Table[(ds[yv[[j]]] /. ypt) === Together[Sum[(A[[i]] /. par /. ypt) (D[vars[[i]] /. par, yv[[j]]] /. ypt), {i, 3}]], {j, 3}];
gate["change_of_variables_chain_rule", chain];
dens = Denominators[ds];
pr["TOOL denominators after change: ", InputForm[dens]];
linIn[x_] := AllTrue[dens, Exponent[#, x] <= 1 &];
lin = Select[yv, linIn];
pr["TOOL variables with all denominators linear: ", lin];
If[lin === {}, pr["TOOL no variable with linear denominators; Rookie not applicable"]; Put[<|"gates" -> gates, "denominators" -> dens|>, FileNameJoin[{out, "canonical.m"}]]; pr["DONE canonical"]; Exit[]];
x = First[lin];
blocks = EntangledBlocksIndices[ds];
pr["TOOL diagonal blocks (", Length[blocks], "): sizes ", Length /@ blocks];
ok = Table[Module[{b, tr},
    NewDSystem[b, x -> ds[x][[ii, ii]]];
    TimeConstrained[
      tr = Rookie[b, x, ep]; Transform[b, tr];
      If[Length[ii] > 1, tr = FactorOut[b[x], x, ep, -1] /. _C -> 1; Transform[b, tr]];
      Transform[ds, HistoryConsolidate[b], ii];
      EFormQ[ds[x][[ii, ii]], ep], 1800, $Aborted]], {ii, blocks}];
pr["TOOL diagonal blocks in epsilon form along ", x, ": ", Count[ok, True], " of ", Length[blocks], "; timed out ", Count[ok, $Aborted]];
gate["diagonal_blocks_eform", AllTrue[ok, TrueQ]];
gate["full_eform_along_x", EFormQ[ds[x], ep]];
Put[<|"variable" -> x, "change" -> par, "blocks" -> blocks, "blockEForm" -> ok, "T" -> HistoryConsolidate[ds], "gates" -> gates|>, FileNameJoin[{out, "canonical.m"}]];
pr["DONE canonical"];
