(* s06 step 2b: differential equations of the masters of one representative RR family.
   DE_STEP=prepare : derivatives of the masters w.r.t. p.q, q.k1, p.k1 (FeynCalc), Kira target file + job.
   DE_STEP=assemble: import the Kira reduction, build A_s, A_t, A_w, check integrability, factor denominators. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
r5 = "/u/home/r/rushil/polarized_sidis_n3lo/common/s05_result";
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
kdir = "/u/scratch/r/rushil/polarized_sidis_n3lo_work/s05_kira/RR";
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
   Select[ReadList[FileNameJoin[{fdir, "results", name, "masters"}], String], StringContainsQ[#, "["] &];
pr["TOOL family=", name, " masters=", Length[mlist]];
vecs = {p, q, k1};
sps = {SPD[p, q], SPD[q, k1], SPD[p, k1]};
kinFull = {SPD[p, p] -> 0, SPD[k1, k1] -> 0, SPD[q, q] -> -Q2, SPD[p, q] -> (pq /. kin), SPD[q, k1] -> (qk /. kin), SPD[p, k1] -> (pk /. kin)};
Switch[Environment["DE_STEP"],
 "prepare",
  (* O_ab M = v_a . dM/dv_b for v in {p, q, k1}: derivatives w.r.t. the external momentum vectors *)
  derivs = Table[ExpandScalarProduct[Contract[FVD[va, mu] FCLoopGLIDifferentiate[m, {topo0}, FVD[vb, mu]]]],
    {m, mlist}, {va, vecs}, {vb, vecs}];
  targets = DeleteDuplicates@Cases[derivs, _GLI, Infinity];
  gate["derivatives_computed", FreeQ[derivs, FCLoopGLIDifferentiate] && Length[targets] > 0];
  pr["TOOL derivative targets=", Length[targets], " max r,s=", KiraGetRS[FCLoopFindSectors[targets], Max -> True]];
  KiraCreateIntegralFile[Total[targets], topoK, kdir, KiraIntegrals -> "DETargets"];
  Put[<|"family" -> name, "masters" -> mlist, "derivs" -> derivs, "targets" -> targets|>, FileNameJoin[{out, "de_prepare.m"}]],
 "assemble",
  prep = Get[FileNameJoin[{out, "de_prepare.m"}]];
  rules = KiraImportResults[fid, kdir, KiraIntegrals -> "DETargets"];   (* the function appends the family name *)
  red = prep["derivs"] /. rules /. kinFull /. D -> 4 - 2 ep;   (* O_ab M_i in terms of masters *)
  gate["all_targets_reduced", FreeQ[red /. Thread[prep["masters"] -> 0], GLI]];
  nm = Length[prep["masters"]];
  (* invariants and the action of O_ab on them: O_ab (v_c.v_d) = delta_bc v_a.v_d + delta_bd v_c.v_a *)
  invs = {{p, p}, {k1, k1}, {q, q}, {p, q}, {q, k1}, {p, k1}};
  ops = Flatten[Table[{va, vb}, {va, vecs}, {vb, vecs}], 1];
  cmat = Table[(If[op[[2]] === iv[[1]], SPD[op[[1]], iv[[2]]], 0] + If[op[[2]] === iv[[2]], SPD[iv[[1]], op[[1]]], 0]) /. kinFull,
    {op, ops}, {iv, invs}];
  gate["operator_matrix_rank_6", MatrixRank[cmat /. {s -> 3/7, t -> -5/11, w -> 2/13, Q2 -> 1}] === 6];
  (* R[[op, i, k]]: coefficient of master k in O_op M_i *)
  R = Table[Coefficient[Expand[red[[i, Sequence @@ (Position[vecs, #][[1, 1]] & /@ op)]]], prep["masters"][[k]]], {op, ops}, {i, nm}, {k, nm}];
  X = Table[LinearSolve[cmat, R[[All, i, k]]], {i, nm}, {k, nm}];      (* X[[i,k,inv]] = d M_i / d inv, coeff of M_k *)
  gate["overdetermined_system_consistent", And @@ Flatten@Table[Together[cmat . X[[i, k]] - R[[All, i, k]]] === ConstantArray[0, 9], {i, nm}, {k, nm}]];
  dsp = Table[X[[All, All, 3 + j]], {j, 3}];                         (* d/d(p.q), d/d(q.k1), d/d(p.k1) *)
  jac = Table[D[{pq, qk, pk} /. kin, x], {x, {s, t, w}}];
  A = Table[Together[Sum[jac[[v, j]] dsp[[j]], {j, 3}] /. Q2 -> 1], {v, 3}];
  integ = And @@ Flatten@Table[Together[D[A[[a]], {s, t, w}[[b]]] - D[A[[b]], {s, t, w}[[a]]] + A[[a]].A[[b]] - A[[b]].A[[a]]] === ConstantArray[0, Dimensions[A[[1]]]], {a, 3}, {b, a + 1, 3}];
  gate["integrability", integ];
  dens = DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[A]];
  dens = Select[dens, !FreeQ[#, s | t | w] &];
  pr["TOOL candidate letters (denominator factors in s,t,w at Q2=1)=", Length[dens]];
  Put[<|"family" -> name, "A" -> A, "letters" -> dens, "Gates" -> gates|>, FileNameJoin[{out, "de_result.m"}]];
  Export[FileNameJoin[{out, "de_letters.txt"}], ToString[InputForm[dens]], "Text"]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE de ", Environment["DE_STEP"]];
