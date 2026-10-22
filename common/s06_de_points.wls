(* s06 step 2b/2e: differential equations of the masters of the representative RR family rr129.
   Reads the derivatives from s06_de.wls (DE_STEP=prepare) and their Kira reduction (s06_de_kira.sh); builds
   A_s, A_t, A_w at Q2 = 1 from the mass-shell-preserving operator combinations.
   Default mode: checks at exact rational points (master list, scaling, shell consistency, integrability) and
   candidate letters. DE_MODE=matrix: symbolic A on parallel kernels, checked against the points.
   DE_BASIS=ffb: use the d-factorizing basis (outputs with suffix _ffb). *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
r5 = "/u/home/r/rushil/polarized_sidis_n3lo/common/s05_result";
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
kdir = "/u/scratch/r/rushil/polarized_sidis_n3lo_work/s05_kira/RR";
(* DE_BASIS=ffb: d-factorizing basis from s06_factorized_basis.wls, reduced in its own Kira directory; outputs get "_ffb" *)
ffb = Environment["DE_BASIS"] === "ffb"; sfx = If[ffb, "_ffb", ""];
If[ffb, kdir = "/u/scratch/r/rushil/polarized_sidis_n3lo_work/s06_ffb"];
$FeynCalcStartupMessages = False; $LoadAddOns = {"FeynHelpers"}; Needs["FeynCalc`"];
fam = Get[FileNameJoin[{r5, "families.m"}]];
kin = fam["Kinematics"];                                   (* {pq -> ..., qk -> ..., pk -> ...} from s05 *)
masters = Import[FileNameJoin[{r5, "masters.json"}], "RawJSON"]["families"];
pick = First@MinimalBy[Select[masters, #["kind"] === "RR" && #["denominators"] === 9 &], Abs[#["masters"] - 30] &];
name = pick["family"]; fdir = FileNameJoin[{kdir, name}];
topoK = SelectFirst[fam["RR"][[5, 2]], ToString[#[[1]]] === name &] /. mcut -> 0;   (* with kinematics *)
topo0 = ReplacePart[topoK, 5 -> {}];                                              (* no kinematics: SPs free *)
fid = topoK[[1]];
mlist = GLI[fid, ToExpression["{" <> StringCases[First[StringSplit[#, "#"]], "[" ~~ x__ ~~ "]" :> x][[1]] <> "}"]] & /@
   Select[ReadList[FileNameJoin[{fdir, If[ffb, "preferred", "preferred_masters"]}], String], StringContainsQ[#, "["] &];
pr["TOOL family=", name, " masters=", Length[mlist]];
gate["master_list_complete", Length[mlist] === pick["masters"] && Length[mlist] > 0];
vecs = {p, q, k1};
sps = {SPD[p, q], SPD[q, k1], SPD[p, k1]};
kinFull = {SPD[p, p] -> 0, SPD[k1, k1] -> 0, SPD[q, q] -> -Q2, SPD[p, q] -> (pq /. kin), SPD[q, k1] -> (qk /. kin), SPD[p, k1] -> (pk /. kin)};
kinFull = DeleteDuplicates@Join[kinFull, FCI[kinFull]];   (* rules must also match FeynCalc's internal Pair form *)

prep = Get[FileNameJoin[{out, "de_prepare" <> sfx <> ".m"}]];
rules = KiraImportResults[fid, kdir, KiraIntegrals -> "DETargets"];
ms = prep["masters"]; nm = Length[ms]; tg = prep["targets"];
gate["master_list_complete_points", nm === 29];
rhs = AssociationThread[First /@ rules, Last /@ rules];
  (* coefficient table at Q2 = 1: target t -> master k, each entry simplified on its own *)
cT = Table[If[MemberQ[ms, tt], If[tt === ms[[k]], 1, 0],
    Together[Coefficient[rhs[tt], ms[[k]]] /. kinFull /. {D -> 4 - 2 ep, Q2 -> 1}]], {tt, tg}, {k, nm}];   (* loop variable must not be the kinematic t *)
pr["TOOL coefficient table built ", Dimensions[cT]];
tpos = AssociationThread[tg, Range[Length[tg]]];
invs = {{p, p}, {k1, k1}, {q, q}, {p, q}, {q, k1}, {p, k1}};
ops = Flatten[Table[{va, vb}, {va, vecs}, {vb, vecs}], 1];
cmat = Table[(If[op[[2]] === iv[[1]], SPD[op[[1]], iv[[2]]], 0] + If[op[[2]] === iv[[2]], SPD[iv[[1]], op[[1]]], 0]) /. kinFull /. Q2 -> 1,
  {op, ops}, {iv, invs}];
gate["operator_matrix_rank_6", MatrixRank[cmat /. {s -> 3/7, t -> -5/11, w -> 2/13}] === 6];
dcoef = Table[With[{e = Expand[prep["derivs"][[i, Position[vecs, op[[1]]][[1, 1]], Position[vecs, op[[2]]][[1, 1]]]] /. kinFull /. Q2 -> 1]},
    {Coefficient[e, #], tpos[#]} & /@ DeleteDuplicates[Cases[e, _GLI, Infinity]]], {op, ops}, {i, nm}];
Rent[o_, i_, k_] := Total[(#[[1]] cT[[#[[2]], k]]) & /@ dcoef[[o, i]]] /. D -> 4 - 2 ep;
(* Euler scaling: (p.d/dp + q.d/dq + k1.d/dk1) M_i = (2 D - 2 sum of indices) M_i *)
opIndex[a_, b_] := First@Flatten@Position[ops, {a, b}];
scalPt = {s -> 31/17, t -> -23/19, w -> 7/13, ep -> 3/101};
scal = Table[Sum[Rent[o, i, k], {o, {opIndex[p, p], opIndex[q, q], opIndex[k1, k1]}}] /. scalPt, {i, nm}, {k, nm}];
gate["euler_scaling", scal === DiagonalMatrix[Table[(2 (4 - 2 ep) - 2 Total[ms[[i, 2]]]) /. scalPt, {i, nm}]]];
(* derivatives along the mass shell: only operator combinations that leave p^2 and k1^2 unchanged *)
lam = NullSpace[Transpose[cmat[[All, {1, 2}]]]];
cred = Map[Together, lam . cmat[[All, 3 ;; 6]], {2}];                    (* unknowns: d/dq^2, d/dpq, d/dqk, d/dpk *)
pr["TOOL shell-preserving operator combinations: ", Length[lam]];
sel4 = SelectFirst[Subsets[Range[Length[lam]], {4}], MatrixRank[cred[[#]] /. {s -> 3/7, t -> -5/11, w -> 2/13}] === 4 &];
gate["shell_system_rank_4", ListQ[sel4]];
inv4 = Map[Together, Inverse[cred[[sel4]]], {2}];
jac = Table[D[{pq, qk, pk} /. kin, x] /. Q2 -> 1, {x, {s, t, w}}];
(* A_v = sum_o W[[v, o]] R_o *)
W = Table[Together[Sum[jac[[v, j]] inv4[[1 + j, r]] lam[[sel4[[r]], o]], {j, 3}, {r, 4}]], {v, 3}, {o, 9}];
pts0 = Table[{s -> RandomInteger[{2, 97}]/RandomInteger[{2, 89}], t -> -RandomInteger[{2, 97}]/RandomInteger[{2, 89}],
    w -> RandomInteger[{2, 97}]/RandomInteger[{2, 89}], ep -> RandomInteger[{2, 97}]/RandomInteger[{101, 197}]}, {2}];
(* DE_MODE=matrix: symbolic A_s, A_t, A_w at Q2 = 1, entry-wise on parallel kernels; checked against the point-built A *)
If[Environment["DE_MODE"] === "matrix",
  vars = {s, t, w};
  Aent[v_, i_, k_, sub_] := Together[Sum[(W[[v, o]] /. sub) (Rent[o, i, k] /. sub), {o, 9}]];
  pr["TOOL parallel kernels ", Length[LaunchKernels[ToExpression[Environment["NSLOTS"]]]]];
  DistributeDefinitions[cT, dcoef, W, Rent];
  Amat = ParallelTable[Together[Sum[W[[v, o]] Rent[o, i, k], {o, 9}]], {v, 3}, {i, nm}, {k, nm}, Method -> "FinestGrained"];
  pr["TOOL symbolic A built ", Dimensions[Amat], " leafcount ", LeafCount[Amat], " nonzero ", Count[Flatten[Amat], Except[0]]];
  gate["matrix_matches_points", And @@ Flatten@Table[(Amat[[v]] /. pt) === Table[Aent[v, i, k, pt], {i, nm}, {k, nm}], {v, 3}, {pt, pts0}]];
  gate["matrix_integrability_points", And @@ Flatten@Table[
      Together[(D[Amat[[a]], vars[[b]]] /. pt) - (D[Amat[[b]], vars[[a]]] /. pt) + (Amat[[a]] /. pt) . (Amat[[b]] /. pt) - (Amat[[b]] /. pt) . (Amat[[a]] /. pt)] === ConstantArray[0, {nm, nm}],
      {a, 3}, {b, a + 1, 3}, {pt, pts0}]];
  (* every denominator factor of A must depend on ep alone or on s, t, w alone (d-factorizing basis) *)
  denFacs = DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[Amat]];
  mixed = Select[denFacs, !FreeQ[#, ep] && !FreeQ[#, s | t | w] &];
  pr["TOOL mixed ep-kinematic denominator factors: ", Length[mixed]];
  gate["eps_factorized_denominators", mixed === {}];
  lettersA = Select[DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[Amat]], !FreeQ[#, s | t | w] && FreeQ[#, ep] &];
  pr["TOOL letters of A (denominator factors free of ep) = ", Length[lettersA]];
  Put[<|"family" -> name, "vars" -> vars, "Q2" -> 1, "masters" -> ms, "A" -> Amat, "letters" -> lettersA, "Gates" -> gates|>, FileNameJoin[{out, "de_matrix" <> sfx <> ".m"}]];
  Export[FileNameJoin[{out, "de_letters_matrix" <> sfx <> ".txt"}], StringRiffle[ToString[InputForm[#]] & /@ lettersA, "\n"], "Text"];
  pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE de matrix"]; Exit[]];
restL = Complement[Range[Length[lam]], sel4];
shellOK = And @@ Flatten@Table[Module[{Rp = Table[Rent[o, i, k] /. pt, {o, 9}, {i, nm}, {k, nm}], lp = lam /. pt, cp = cred /. pt, Xp},
      Xp = Table[LinearSolve[cp[[sel4]], Table[lp[[r]] . Rp[[All, i, k]], {r, sel4}]], {i, nm}, {k, nm}];
      Table[Table[cp[[r]] . Xp[[i, k]] - lp[[r]] . Rp[[All, i, k]], {i, nm}, {k, nm}] === ConstantArray[0, {nm, nm}], {r, restL}]], {pt, pts0}];
gate["shell_system_consistent", shellOK];
vars = {s, t, w};
Aent[v_, i_, k_, sub_] := Together[Sum[(W[[v, o]] /. sub) (Rent[o, i, k] /. sub), {o, 9}]];
pts = Table[{s -> RandomInteger[{2, 97}]/RandomInteger[{2, 89}], t -> -RandomInteger[{2, 97}]/RandomInteger[{2, 89}],
    w -> RandomInteger[{2, 97}]/RandomInteger[{2, 89}], ep -> RandomInteger[{2, 97}]/RandomInteger[{101, 197}]}, {2}];
integ = And @@ Flatten@Table[
    Module[{xa = vars[[a]], xb = vars[[b]], dA, Aa, Ab},
      dA = Table[(D[Aent[a, i, k, DeleteCases[pt, xb -> _]], xb] /. pt) - (D[Aent[b, i, k, DeleteCases[pt, xa -> _]], xa] /. pt), {i, nm}, {k, nm}];
      Aa = Table[Aent[a, i, k, pt], {i, nm}, {k, nm}]; Ab = Table[Aent[b, i, k, pt], {i, nm}, {k, nm}];
      pr["TOOL integrability point pair ", {a, b}, " done"];
      Together[dA + Aa . Ab - Ab . Aa] === ConstantArray[0, {nm, nm}]], {a, 3}, {b, a + 1, 3}, {pt, pts}];
gate["integrability_points", integ];
(* candidate letters: irreducible s,t,w factors of the denominators of the reduction coefficients and of the solved block *)
facs = DeleteDuplicates@Flatten[{FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[cT], FactorList[Denominator[#]][[All, 1]] & /@ Flatten[inv4]}];
letters = Select[facs, !FreeQ[#, s | t | w] && FreeQ[#, ep] &];
pr["TOOL candidate letters (superset) = ", Length[letters]];
Put[<|"family" -> name, "letters" -> letters, "Gates" -> gates|>, FileNameJoin[{out, "de_points_result" <> sfx <> ".m"}]];
Export[FileNameJoin[{out, "de_letters_points" <> sfx <> ".txt"}], StringRiffle[ToString[InputForm[#]] & /@ letters, "\n"], "Text"];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE de points"];
