(* s06 step 2b: differential equations of the masters of one representative RR family.
   DE_STEP=prepare : derivatives of the masters w.r.t. p.q, q.k1, p.k1 (FeynCalc), Kira target file + job.
   DE_STEP=assemble: import the Kira reduction, build A_s, A_t, A_w, check integrability, factor denominators. *)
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
Switch[Environment["DE_STEP"],
 "prepare",
  (* O_ab M = v_a . dM/dv_b for v in {p, q, k1}: derivatives w.r.t. the external momentum vectors *)
  derivs = Table[ExpandScalarProduct[Contract[FVD[va, mu] FCLoopGLIDifferentiate[m, {topo0}, FVD[vb, mu]]]],
    {m, mlist}, {va, vecs}, {vb, vecs}];
  (* absorb leftover loop-momentum scalar products into the family: GLI -> explicit integrals -> back onto topo0 *)
  toFamily[e_] := Module[{x = FCLoopFromGLI[e, {topo0}], r},
     r = FCLoopFindTopologies[x, {r1, r2}, PreferredTopologies -> {topo0}, FCVerbose -> -1];
     FCLoopApplyTopologyMappings[r[[1]], {{}, {topo0}}]];   (* turns GLIProduct[numerator, GLI] into GLIs of topo0 *)
  derivs = Map[toFamily, derivs, {3}];
  gate["derivatives_in_family", FreeQ[derivs /. GLI[fid, _] -> 0, GLI] && FreeQ[derivs, Pair[Momentum[r1 | r2, ___], _] | Pair[_, Momentum[r1 | r2, ___]]]];
  targets = DeleteDuplicates@Cases[derivs, _GLI, Infinity];
  gate["derivatives_computed", FreeQ[derivs, FCLoopGLIDifferentiate] && Length[targets] > 0];
  pr["TOOL derivative targets=", Length[targets], " max r,s=", KiraGetRS[FCLoopFindSectors[targets], Max -> True]];
  KiraCreateIntegralFile[Total[targets], topoK, kdir, KiraIntegrals -> "DETargets"];
  Put[<|"family" -> name, "masters" -> mlist, "derivs" -> derivs, "targets" -> targets|>, FileNameJoin[{out, "de_prepare" <> sfx <> ".m"}]],
 "assemble",
  prep = Get[FileNameJoin[{out, "de_prepare" <> sfx <> ".m"}]];
  rules = KiraImportResults[fid, kdir, KiraIntegrals -> "DETargets"];   (* the function appends the family name *)
  ms = prep["masters"]; nm = Length[ms]; tg = prep["targets"];
  gate["all_targets_reduced", SubsetQ[Join[First /@ rules, ms], tg]];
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
  sel = SelectFirst[Subsets[Range[9], {6}], MatrixRank[cmat[[#]] /. {s -> 3/7, t -> -5/11, w -> 2/13}] === 6 &];
  inv = Together[Inverse[cmat[[sel]]]];
  jac = Table[D[{pq, qk, pk} /. kin, x] /. Q2 -> 1, {x, {s, t, w}}];
  (* combined weights: A_v = sum_r W[[v, r]] R_{sel_r} *)
  W = Table[Together[Sum[jac[[v, j]] inv[[3 + j, r]], {j, 3}]], {v, 3}, {r, 6}];
  A = Table[With[{e = Together[Sum[W[[v, r]] Rent[sel[[r]], i, k], {r, 6}]]}, If[k === nm, ClearSystemCache[]]; e], {v, 3}, {i, nm}, {k, nm}];
  pr["TOOL A built"];
  pts = Table[{s -> RandomInteger[{2, 97}]/RandomInteger[{2, 89}], t -> -RandomInteger[{2, 97}]/RandomInteger[{2, 89}],
      w -> RandomInteger[{2, 97}]/RandomInteger[{2, 89}], ep -> RandomInteger[{2, 97}]/RandomInteger[{101, 197}]}, {3}];
  rest = Complement[Range[9], sel];
  consistent = And @@ Flatten@Table[
      Module[{Rp = Table[Rent[o, i, k] /. pt, {o, 9}, {i, nm}, {k, nm}], Xp},
        Xp = (inv /. pt) . Rp[[sel]];
        And @@ Table[(cmat[[r]] /. pt) . Xp - Rp[[r]] === ConstantArray[0, {nm, nm}], {r, rest}]], {pt, pts}];
  gate["overdetermined_system_consistent", consistent];
  vars = {s, t, w};
  integ = And @@ Flatten@Table[
      Module[{dA = Table[(D[A[[a, i, k]], vars[[b]]] - D[A[[b, i, k]], vars[[a]]]) /. pt, {i, nm}, {k, nm}],
              Aa = A[[a]] /. pt, Ab = A[[b]] /. pt},
        (dA + Aa . Ab - Ab . Aa) === ConstantArray[0, {nm, nm}]], {a, 3}, {b, a + 1, 3}, {pt, pts}];
  gate["integrability", integ];
  dens = DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[A]];
  dens = Select[dens, !FreeQ[#, s | t | w] &];
  pr["TOOL candidate letters (denominator factors in s,t,w at Q2=1)=", Length[dens]];
  Put[<|"family" -> name, "A" -> A, "letters" -> dens, "Gates" -> gates|>, FileNameJoin[{out, "de_result.m"}]];
  Export[FileNameJoin[{out, "de_letters.txt"}], ToString[InputForm[dens]], "Text"]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE de ", Environment["DE_STEP"]];
