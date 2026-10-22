(* s06 step 2c/2f: automatic epsilon-form attempt for family rr129 with Libra (54df72bcba84).
   Input: symbolic A_s, A_t, A_w at Q2 = 1 (s06_result/de_matrix[_ffb].m; DE_BASIS=ffb selects the d-factorizing basis).
   Variable: the first of s, t, w in which every denominator is linear; only if none exists, the rationalizing
   variables of the root letter (s06_result/roots.m), checked against the chain rule. Libra steps used: Rookie
   (balances; given the denominators normalized to x + c), FactorOut, Transform; diagonal blocks first. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
sfx = If[Environment["DE_BASIS"] === "ffb", "_ffb", ""];
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
dm = Get[FileNameJoin[{out, "de_matrix" <> sfx <> ".m"}]]; A = dm["A"]; vars = dm["vars"]; nm = Length[dm["masters"]];
NewDSystem[ds, Thread[vars -> A]];
linIn[dd_, x_] := AllTrue[dd, Exponent[#, x] <= 1 &];
dens = Denominators[ds];
pr["TOOL denominators: ", InputForm[dens]];
lin = Select[vars, linIn[dens, #] &];
pr["TOOL original variables with all denominators linear: ", lin];
If[lin === {},
  rt = Get[FileNameJoin[{out, "roots.m"}]];
  par = First[rt["parametrizations"][[1, 2]]] /. t[i_Integer] :> Symbol["y" <> ToString[i]];
  yv = {y1, y2, y3}; pr["TOOL change of variables ", InputForm[par]];
  ChangeVar[ds, par, yv];
  ypt = {y1 -> 7/5, y2 -> 3/11, y3 -> 2/9, ep -> 5/103};
  gate["change_of_variables_chain_rule", And @@ Table[(ds[yv[[j]]] /. ypt) === Together[Sum[(A[[i]] /. par /. ypt) (D[vars[[i]] /. par, yv[[j]]] /. ypt), {i, 3}]], {j, 3}]];
  dens = Denominators[ds]; lin = Select[yv, linIn[dens, #] &];
  pr["TOOL new variables with all denominators linear: ", lin]];
If[lin === {}, pr["TOOL no variable with linear denominators; Rookie not applicable"];
  Put[<|"gates" -> gates, "denominators" -> dens|>, FileNameJoin[{out, "canonical" <> sfx <> ".m"}]]; pr["DONE canonical"]; Exit[]];
x = First[lin];
monic[m_] := Append[DeleteDuplicates[Together[#/Coefficient[#, x]] & /@ Select[Denominators[m], !FreeQ[#, x] &]], 1/x];
blocks = EntangledBlocksIndices[ds];
pr["TOOL variable ", x, "; diagonal blocks (", Length[blocks], "): sizes ", Length /@ blocks];
ok = Table[Module[{b, tr, r},
    NewDSystem[b, x -> ds[x][[ii, ii]]];
    r = TimeConstrained[
      tr = Rookie[b, x, ep, monic[b]]; Transform[b, tr];
      If[Length[ii] > 1, tr = FactorOut[b[x], x, ep, -1] /. _C -> 1; Transform[b, tr]];
      Transform[ds, HistoryConsolidate[b], ii];
      EFormQ[ds[x][[ii, ii]], ep], 1800, $Aborted];
    pr["TOOL block ", ii, " eform ", r]; r], {ii, blocks}];
pr["TOOL diagonal blocks in epsilon form along ", x, ": ", Count[ok, True], " of ", Length[blocks], "; timed out ", Count[ok, $Aborted]];
gate["diagonal_blocks_eform", AllTrue[ok, TrueQ]];
gate["full_eform_along_x", EFormQ[ds[x], ep]];
Put[<|"variable" -> x, "blocks" -> blocks, "blockEForm" -> ok, "T" -> HistoryConsolidate[ds], "gates" -> gates|>, FileNameJoin[{out, "canonical" <> sfx <> ".m"}]];
pr["DONE canonical"];
