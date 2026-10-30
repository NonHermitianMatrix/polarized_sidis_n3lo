(* s06 step 2b/2e: differential equations of the masters of family FAMILY (s06_family.wl), d-factorizing basis.
   Reads the derivatives from s06_de.wls (DE_STEP=prepare) and their Kira reduction (s06_de_kira.sh); builds
   A_s, A_t, A_w at Q2 = 1 from the mass-shell-preserving operator combinations.
   Default mode: checks at exact rational points (master list, scaling, shell consistency, integrability) and
   candidate letters. DE_MODE=matrix: symbolic A on parallel kernels, checked against the points.
   Outputs in s06_result/fam/<family>/. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];   (* famName, kind, ffbDir, out, famRec *)
r5 = "/u/home/r/rushil/polarized_sidis_n3lo/common/s05_result";
kdir = DirectoryName[ffbDir];          (* Kira directory of the d-factorizing basis (s06_factorized_basis.wls) *)
sfx = If[StringQ[Environment["DE_SFX"]], Environment["DE_SFX"], ""];   (* DE_SFX: separate output names (tests) *)
$FeynCalcStartupMessages = False; $LoadAddOns = {"FeynHelpers"}; Needs["FeynCalc`"];
fam = Get[FileNameJoin[{r5, "families.m"}]];
kin = fam["Kinematics"];                                   (* {pq -> ..., qk -> ..., pk -> ...} from s05 *)
name = famName; fdir = If[StringQ[Environment["KIRA_DIR"]], Environment["KIRA_DIR"], ffbDir];   (* KIRA_DIR: test directory *)
topoK = SelectFirst[fam[kind][[5, 2]], ToString[#[[1]]] === name &] /. mcut -> 0;   (* with kinematics *)
topo0 = ReplacePart[topoK, 5 -> {}];                                              (* no kinematics: SPs free *)
fid = topoK[[1]]; lmom = topoK[[3]];                                              (* loop momenta of this family *)
mlist = GLI[fid, ToExpression["{" <> StringCases[First[StringSplit[#, "#"]], "[" ~~ x__ ~~ "]" :> x][[1]] <> "}"]] & /@
   Select[ReadList[FileNameJoin[{fdir, "preferred"}], String], StringContainsQ[#, "["] &];
pr["TOOL family=", name, " (", kind, ") masters=", Length[mlist]];
gate["master_list_complete", Length[mlist] === famRec["masters"] && Length[mlist] > 0];
vecs = {p, q, k1};
sps = {SPD[p, q], SPD[q, k1], SPD[p, k1]};
kinFull = {SPD[p, p] -> 0, SPD[k1, k1] -> 0, SPD[q, q] -> -Q2, SPD[p, q] -> (pq /. kin), SPD[q, k1] -> (qk /. kin), SPD[p, k1] -> (pk /. kin)};
kinFull = DeleteDuplicates@Join[kinFull, FCI[kinFull]];   (* rules must also match FeynCalc's internal Pair form *)

prep = Get[FileNameJoin[{out, "de_prepare.m"}]];   (* input never suffixed; DE_SFX names the outputs only *)
tStart = AbsoluteTime[]; tm[label_] := pr["TIME ", label, " ", Round[AbsoluteTime[] - tStart, 0.1], " s"];   (* phase timings *)
ampMode = Environment["DE_MODE"] === "amplitudes";   (* direct route: no reduction of the targets is read *)
rules = If[ampMode, {}, KiraImportResults[fid, kdir, KiraIntegrals -> "DETargets"]];
tm["Kira results imported"];
ms = prep["masters"]; nm = Length[ms]; tg = prep["targets"];
gate["master_list_complete_points", nm === Length[mlist] && nm === famRec["masters"]];
If[!ampMode, rhs = AssociationThread[First /@ rules, Last /@ rules];
  gate["targets_reduce_to_masters", SubsetQ[Join[Keys[rhs], ms], tg] && AllTrue[Values[rhs], FreeQ[# /. Thread[ms -> 0], GLI] &]];
  (* coefficient table at Q2 = 1: target t -> master k, each entry simplified on its own *)
(* DE_CT=fast: a reduction is linear in the masters, so CoefficientArrays gives all coefficients of a target in one pass;
   no per-coefficient Together (every DE entry is normalized once by the Together of its merged sum). Default: the
   validated per-coefficient table. *)
cT = If[Environment["DE_CT"] === "fast",
  Table[If[MemberQ[ms, tt], Table[If[tt === ms[[k]], 1, 0], {k, nm}],
      Normal[CoefficientArrays[rhs[tt], ms][[2]]] /. kinFull /. {D -> 4 - 2 ep, Q2 -> 1}], {tt, tg}],
  Table[If[MemberQ[ms, tt], If[tt === ms[[k]], 1, 0],
    Together[Coefficient[rhs[tt], ms[[k]]] /. kinFull /. {D -> 4 - 2 ep, Q2 -> 1}]], {tt, tg}, {k, nm}]];   (* loop variable must not be the kinematic t *)
tm["coefficient table"];
pr["TOOL coefficient table built ", Dimensions[cT]]];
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
If[!ampMode, scal = Table[Sum[Rent[o, i, k], {o, {opIndex[p, p], opIndex[q, q], opIndex[k1, k1]}}] /. scalPt, {i, nm}, {k, nm}];
  gate["euler_scaling", scal === DiagonalMatrix[Table[(2 (4 - 2 ep) - 2 Total[ms[[i, 2]]]) /. scalPt, {i, nm}]]]];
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
(* DE_MODE=amplitudes: write d/dv M_i = sum_t kap_v(i,t) target_t (v = s, t, w; i = 1..nm; zero ones skipped) in Kira's
   amplitude format (one "family[indices]*(coefficient)" per line, amplitudes separated by an empty line) for
   amplitude_translate; Kira's coefficients of the masters in amplitude j are then the entries A_v[i, k] (s06_de_direct.wls).
   Coefficients in Kira's variables: s, t, w at qq = 1, dimension d. Map: amplitudes_DE.m (order of {v, i}). *)
If[ampMode,
  dK = Symbol["d"];
  kapD = Table[Select[{#[[1, 2]], Together[Total[#[[All, 1]]] /. D -> dK]} & /@
       GatherBy[Flatten[Table[{W[[v, o]] #[[1]], #[[2]]} & /@ dcoef[[o, i]], {o, 9}], 1], Last], #[[2]] =!= 0 &], {v, 3}, {i, nm}];
  gate["amplitude_coefficients_free_of_ep", FreeQ[kapD, ep]];
  amps = Flatten[Table[If[kapD[[v, i]] === {}, Nothing, {v, i}], {v, 3}, {i, nm}], 1];
  kiraInt[g_] := name <> "[" <> StringRiffle[ToString /@ g[[2]], ", "] <> "]";
  ampText = StringRiffle[Table[StringRiffle[(kiraInt[tg[[#[[1]]]]] <> "*(" <> ToString[InputForm[#[[2]]]] <> ")") & /@ kapD[[a[[1]], a[[2]]]], "\n"], {a, amps}], "\n\n"];
  Export[FileNameJoin[{fdir, "amplitudes_DE"}], "---\n" <> ampText <> "\n---\n", "Text"];
  Put[<|"family" -> name, "amps" -> amps, "masters" -> ms, "vars" -> {s, t, w}, "kap" -> kapD|>, FileNameJoin[{out, "amplitudes_DE" <> sfx <> ".m"}]];
  pr["TOOL amplitudes written: ", Length[amps], " (of ", 3 nm, "); terms ", Total[Length /@ Flatten[kapD, 1]], "; file ", FileNameJoin[{fdir, "amplitudes_DE"}]];
  pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE de amplitudes"]; Exit[]];
If[Environment["DE_MODE"] === "matrix",
  vars = {s, t, w};
  Aent[v_, i_, k_, sub_] := Together[Sum[(W[[v, o]] /. sub) (Rent[o, i, k] /. sub), {o, 9}]];
  pr["TOOL parallel kernels ", Length[LaunchKernels[ToExpression[Environment["NSLOTS"]]]]];
  (* d/dv M_i = sum_o W[v,o] (op_o M_i) = sum_t kap_v(i,t) (target t); the coefficients of each target are merged over the
     operators first (kinematics only, cheap), so every entry is ONE sum over the targets of master i:
     A[v,i,k] = sum_t kap_v(i,t) cT[t,k]; rows (v,i) are the parallel tasks. Checked against Aent (operator sums) at points. *)
  kapList = Table[Select[{#[[1, 2]], Together[Total[#[[All, 1]]] /. D -> 4 - 2 ep]} & /@
       GatherBy[Flatten[Table[{W[[v, o]] #[[1]], #[[2]]} & /@ dcoef[[o, i]], {o, 9}], 1], Last], #[[2]] =!= 0 &], {v, 3}, {i, nm}];
  pr["TOOL merged target coefficients per master and variable: mean ", N[Mean[Flatten[Map[Length, kapList, {2}]]], 3], " (operator terms before merging: ",
    N[Mean[Flatten[Table[Total[Length /@ dcoef[[All, i]]], {i, nm}]]], 3], ")"];
  DistributeDefinitions[cT, kapList];
  Amat = ParallelTable[With[{kl = kapList[[v, i]]}, Table[Together[Total[(#[[2]] cT[[#[[1]], k]]) & /@ kl]], {k, nm}]], {v, 3}, {i, nm}, Method -> "FinestGrained"];
  tm["symbolic A"];
  pr["TOOL symbolic A built ", Dimensions[Amat], " leafcount ", LeafCount[Amat], " nonzero ", Count[Flatten[Amat], Except[0]]];
  (* exact check points where no denominator of A, of the reduction table or of the operator weights vanishes (two random
     points hit a pole of a small sector, RR0244: 1/0 made both point gates fail) *)
  denPts = DeleteDuplicates[Denominator /@ DeleteCases[Flatten[{Amat, cT, W}], 0]];
  pts0 = Module[{pt, acc = {}}, While[Length[acc] < 2,
      pt = {s -> RandomInteger[{2, 97}]/RandomInteger[{2, 89}], t -> -RandomInteger[{2, 97}]/RandomInteger[{2, 89}],
        w -> RandomInteger[{2, 97}]/RandomInteger[{2, 89}], ep -> RandomInteger[{2, 97}]/RandomInteger[{101, 197}]};
      If[FreeQ[Together[denPts /. pt], 0], AppendTo[acc, pt]]]; acc];
  gate["matrix_matches_points", And @@ Flatten@Table[(Amat[[v]] /. pt) === Table[Aent[v, i, k, pt], {i, nm}, {k, nm}], {v, 3}, {pt, pts0}]];
  (* derivative at an exact point: the other variables are fixed first, then one derivative of a much smaller
     expression (same value as D[m, x] /. pt, without differentiating the full symbolic matrix) *)
  dAt[m_, x_, pt_] := D[m /. DeleteCases[pt, x -> _], x] /. pt;
  gate["matrix_integrability_points", And @@ Flatten@Table[
      Together[dAt[Amat[[a]], vars[[b]], pt] - dAt[Amat[[b]], vars[[a]], pt] + (Amat[[a]] /. pt) . (Amat[[b]] /. pt) - (Amat[[b]] /. pt) . (Amat[[a]] /. pt)] === ConstantArray[0, {nm, nm}],
      {a, 3}, {b, a + 1, 3}, {pt, pts0}]];
  (* every denominator factor of A must depend on ep alone or on s, t, w alone (d-factorizing basis) *)
  tm["point checks"];
  denFacs = DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[Amat]];
  mixed = Select[denFacs, !FreeQ[#, ep] && !FreeQ[#, s | t | w] &];
  pr["TOOL mixed ep-kinematic denominator factors: ", Length[mixed]];
  gate["eps_factorized_denominators", mixed === {}];
  lettersA = Select[DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[Amat]], !FreeQ[#, s | t | w] && FreeQ[#, ep] &];
  pr["TOOL letters of A (denominator factors free of ep) = ", Length[lettersA]];
  tm["denominator factors and letters"];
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
