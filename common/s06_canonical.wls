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
(* residue eigenvalues of a block at its finite singular points and at infinity, for diagnosis *)
resEV[m_] := Module[{pts = x /. Solve[# == 0, x][[1]] & /@ Select[Denominators[m], !FreeQ[#, x] && # =!= 1/x &]},
   Join[Table[{x0, Eigenvalues[Together[SeriesCoefficient[(x - x0) m, {x, x0, 0}]]]}, {x0, DeleteDuplicates[pts]}],
     {{Infinity, Eigenvalues[Together[-SeriesCoefficient[(1/x) (m /. x -> 1/x) / x^0, {x, 0, 0}]]]}}]];
mus = {-1, 1/3, 7/5, -11/13};   (* FactorOut needs a generic value of ep *)
(* one attempt on a diagonal block: optional Factor + Fuchsify (T0), Rookie balances (T1), FactorOut (T2);
   returns {True, T0.T1.T2} if the transformed block is in epsilon form *)
attempt[blk_, fuchs_] := Module[{b, T0, T1, T2, m1, r = False},
   NewDSystem[b, x -> If[fuchs, Map[Factor, blk, {2}], blk]];
   T0 = IdentityMatrix[Length[blk]];
   If[fuchs, pr["TOOL   poles (position, Poincare rank): ", InputForm[PolesInfo[b[x], x]]];
     T0 = Quiet[Fuchsify[b, x]]; If[MatrixQ[T0], Transform[b, T0], T0 = IdentityMatrix[Length[blk]]]];
   T1 = Rookie[b, x, ep, monic[b]]; Transform[b, T1]; m1 = b[x];
   If[EFormQ[m1, ep], T2 = IdentityMatrix[Length[blk]]; r = True,
     Do[T2 = Quiet[FactorOut[m1, x, ep, mu] /. _C -> 1];
       If[MatrixQ[T2] && Quiet[Det[T2]] =!= 0 && EFormQ[Together[Transform[m1, T2, x]], ep], r = True; Break[]], {mu, mus}]];
   If[!r, pr["TOOL   residue eigenvalues after Rookie: ", InputForm[Map[Simplify, resEV[m1], {3}]]]];
   {r, If[r, Together[T0 . T1 . T2], None]}];
ok = Table[Module[{res},
    res = TimeConstrained[attempt[ds[x][[ii, ii]], False], 1800, {$Aborted, None}];
    If[res[[1]] =!= True, pr["TOOL block ", ii, " direct path failed; trying Factor + Fuchsify first"];
      res = TimeConstrained[attempt[ds[x][[ii, ii]], True], 1800, {$Aborted, None}]];
    If[res[[1]] === True, Transform[ds, res[[2]], ii]];
    pr["TOOL block ", ii, " eform ", res[[1]]]; res[[1]]], {ii, blocks}];
pr["TOOL diagonal blocks in epsilon form along ", x, ": ", Count[ok, True], " of ", Length[blocks], "; timed out ", Count[ok, $Aborted]];
gate["diagonal_blocks_eform", AllTrue[ok, TrueQ]];
gate["full_eform_along_x", EFormQ[ds[x], ep]];
Put[<|"variable" -> x, "blocks" -> blocks, "blockEForm" -> ok, "T" -> HistoryConsolidate[ds], "gates" -> gates|>, FileNameJoin[{out, "canonical" <> sfx <> ".m"}]];
pr["DONE canonical"];
