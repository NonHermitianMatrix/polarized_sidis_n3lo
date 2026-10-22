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
sps = {SPD[p, q], SPD[q, k1], SPD[p, k1]};
kinFull = {SPD[p, p] -> 0, SPD[k1, k1] -> 0, SPD[q, q] -> -Q2, SPD[p, q] -> (pq /. kin), SPD[q, k1] -> (qk /. kin), SPD[p, k1] -> (pk /. kin)};
Switch[Environment["DE_STEP"],
 "prepare",
  derivs = Table[FCLoopGLIDifferentiate[m, {topo0}, sp], {m, mlist}, {sp, sps}];
  targets = DeleteDuplicates@Cases[derivs, _GLI, Infinity];
  gate["derivatives_computed", FreeQ[derivs, FCLoopGLIDifferentiate] && Length[targets] > 0];
  pr["TOOL derivative targets=", Length[targets], " max r,s=", KiraGetRS[FCLoopFindSectors[targets], Max -> True]];
  KiraCreateIntegralFile[Total[targets], topoK, kdir, KiraIntegrals -> "DETargets"];
  Put[<|"family" -> name, "masters" -> mlist, "derivs" -> derivs, "targets" -> targets|>, FileNameJoin[{out, "de_prepare.m"}]],
 "assemble",
  prep = Get[FileNameJoin[{out, "de_prepare.m"}]];
  rules = KiraImportResults[fid, fdir, KiraIntegrals -> "DETargets"];
  red = prep["derivs"] /. rules /. kinFull;                  (* d M_i / d(sp_j) in terms of masters *)
  gate["all_targets_reduced", FreeQ[red /. Thread[prep["masters"] -> 0], GLI]];
  dsp = Table[Coefficient[red[[i, j]], prep["masters"][[k]]], {j, 3}, {i, Length[prep["masters"]]}, {k, Length[prep["masters"]]}];
  (* chain rule from (pq, qk, pk) to (s, t, w); Q2 = 1 *)
  jac = D[{pq, qk, pk} /. kin, #] & /@ {s, t, w};
  A = Table[Together[Sum[jac[[v, j]] dsp[[j]], {j, 3}] /. Q2 -> 1], {v, 3}];
  integ = And @@ Flatten@Table[Together[D[A[[a]], {s, t, w}[[b]]] - D[A[[b]], {s, t, w}[[a]]] + A[[a]].A[[b]] - A[[b]].A[[a]]] === ConstantArray[0, Dimensions[A[[1]]]], {a, 3}, {b, a + 1, 3}];
  gate["integrability", integ];
  dens = DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[A]];
  dens = Select[dens, !FreeQ[#, s | t | w] &];
  pr["TOOL candidate letters (denominator factors in s,t,w at Q2=1)=", Length[dens]];
  Put[<|"family" -> name, "A" -> A, "letters" -> dens, "Gates" -> gates|>, FileNameJoin[{out, "de_result.m"}]];
  Export[FileNameJoin[{out, "de_letters.txt"}], ToString[InputForm[dens]], "Text"]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE de ", Environment["DE_STEP"]];
