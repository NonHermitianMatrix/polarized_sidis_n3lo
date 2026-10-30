(* s06 step 2n: canonical form of the full system of family FAMILY (s06_family.wl) (d-factorizing basis): couplings between sectors (last stage of
   Lee's algorithm) with CANONICA 1.0.3, after all diagonal blocks are in epsilon form.
   (1) M_i -> ep^k_i M_i, k of least total excess over order 1 (integer optimization); (2) constant Libra FactorDependence
   per diagonal block where needed; gate: every diagonal block = ep S_I, S_I ep-free;
   (3) variables (u,t,w) with s = s(u,t,w) from Solve[P == u^2, s], so sqrt(P) = u and all letters are real
   (RationalizeRoots' chart gave P = -q^2, complex letters; inspect_sector7_ffb.txt); gates: rational (CANONICA's
   CheckRationality), integrability;
   (4) sector recursion with CANONICA's functions as in its TransformNextSector (CalculateNexta, TransformOffDiagonalBlock,
   TransformDlogToEpsForm), skipping the diagonal step where CheckEpsForm already holds; if the off-diagonal ansatz
   has no solution, raise DDeltaNumeratorDegree 0..4 as documented in the CANONICA paper (attempt 3: default 0
   failed at sector 12 for sub-sector 8); if 4 fails, stop and inspect the coupling block. MAXSECTOR=k stops early (smoke test).
   Gates: all sectors done, CheckEpsForm. Output: offdiag2_ffb.m; per-sector progress offdiag2_progress_ffb.m, from which
   a rerun resumes after an exact consistency check (NORESUME=1 to start over).
   CANONICA's LinearSystemSolver is replaced by s06_canonica_fast.wl (same solution set, exact; self-tested at load). *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];   (* famName, out, ... *)
tStart = AbsoluteTime[]; tm[label_] := pr["TIME ", label, " ", Round[AbsoluteTime[] - tStart, 0.1], " s"];   (* phase timings *)
vars = {s, t, w};
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
An = Get[FileNameJoin[{out, "assemble.m"}]]["A"]; n = Length[An[[1]]];
e0 = Get[FileNameJoin[{out, "eps0.m"}]]; blocks = e0["blocks"]; vars = e0["vars"];   (* rational variables from eps0 *)
lo[e_] := If[e === 0, Infinity, With[{x = Together[e]}, Exponent[Numerator[x], ep, Min] - Exponent[Denominator[x], ep, Min]]];
ord = Table[Min[lo /@ An[[All, i, j]]], {i, n}, {j, n}];
canBlocks = Get[FileNameJoin[{out, "lee.m"}]]["failed"];   (* sectors left for CANONICA's diagonal step *)
inCan[{i_, j_}] := AnyTrue[canBlocks, MemberQ[#, i] && MemberQ[#, j] &];
pr["TOOL sectors for CANONICA's diagonal step: ", canBlocks];
nz = Select[Flatten[Table[{i, j}, {i, n}, {j, n}], 1], ord[[#[[1]], #[[2]]]] =!= Infinity && !inCan[#] &];
res = Minimize[{Total[(kk[#[[1]]] - kk[#[[2]]] + ord[[#[[1]], #[[2]]]] - 1) & /@ nz],
    Join[(kk[#[[1]]] - kk[#[[2]]] + ord[[#[[1]], #[[2]]]] >= 1) & /@ nz, {kk[1] == 0}, Table[-10 <= kk[i] <= 10, {i, n}]]}, Table[kk[i], {i, n}], Integers];
kvec = Table[kk[i], {i, n}] /. res[[2]]; pr["TOOL k_i: ", kvec, " (total excess ", res[[1]], ")"]; tm["eps powers (Minimize)"];
If[!VectorQ[kvec, IntegerQ], pr["TOOL no integer eps normalization exists (Minimize: ", InputForm[res], ")"]; gate["integer_eps_normalization", False]; pr["ALLCHECKS FAIL"]; Exit[]];
A1 = Table[Map[Together, Table[ep^(kvec[[i]] - kvec[[j]]) An[[v, i, j]], {i, n}, {j, n}], {2}], {v, 3}];
gate["vanishes_at_ep0_outside_canonica_sectors", AllTrue[Flatten[Table[If[inCan[{i, j}], 0, A1[[v, i, j]] /. ep -> 0], {v, 3}, {i, n}, {j, n}]], # === 0 &]];
Tc = IdentityMatrix[n];
(* constant (kinematics-independent) eps rescaling of a diagonal block: Libra FactorDependence on the block sampled at
   exact rational points (Libra Tutorial1 Example 5), so the result cannot depend on the kinematics; gate: free of vars *)
smpPts = {Thread[vars -> {3/7, -5/11, 2/13}], Thread[vars -> {5/9, 7/3, -4/17}], Thread[vars -> {11/13, -2/9, 3/19}]};
Do[If[!MemberQ[canBlocks, ii] && !FreeQ[Together[A1[[All, ii, ii]]/ep], ep],
    Module[{smp = Flatten[Table[Together[A1[[v, ii, ii]]/ep] /. pt, {pt, smpPts}, {v, 3}], 1], T3},
      T3 = Quiet[FactorDependence[smp, ep, 1/3] /. _C -> 1];
      If[MatrixQ[T3] && FreeQ[T3, Alternatives @@ vars] && Quiet[Det[T3]] =!= 0, Tc[[ii, ii]] = T3];
      pr["TOOL block ", ii, " constant eps transformation: ", InputForm[T3], If[FreeQ[T3, Alternatives @@ vars], "", " (depends on the kinematics: not used)"]]]], {ii, blocks}];
gate["eps_transformation_constant", FreeQ[Tc, Alternatives @@ vars]]; tm["constant eps transformations"];
Tci = Map[Together, Inverse[Tc], {2}];
A2 = Table[Map[Together, Tci . A1[[v]] . Tc, {2}], {v, 3}];
gate["diagonal_blocks_eps_form", AllTrue[Complement[blocks, canBlocks], Function[ii, AllTrue[Range[3], Function[v, FreeQ[Together[A2[[v, ii, ii]]/ep], ep] && AllTrue[Flatten[A2[[v, ii, ii]] /. ep -> 0], # === 0 &]]]]]];
(* (3) rational variables *)
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/CANONICA/src/CANONICA.m"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_canonica_fast.wl"];   (* one exact sparse RowReduce for CANONICA's linear ansatz equations *)
(* the variables are already rational (s06_eps0_removal.wls removed the square root first): no change here *)
par = e0["change"]; yv = vars;
gate["no_root_left", FreeQ[Get[FileNameJoin[{out, "assemble.m"}]]["T"], Power[_, _Rational]]];
Ay = Table[Map[Together, A2[[j]], {2}] /. ep -> eps, {j, 3}];
(* sqrt(P) becomes i q in these variables if P = -q^2 there (attempt 1: CANONICA rejected the complex unit). The corner
   integral's normalization by sqrt(P) is changed by the constant i where needed (M_m -> i M_m): entry ij scales by i^(d_i - d_j). *)
cplx = Union[Flatten[Position[Ay, _Complex][[All, {2, 3}]]]];
pr["TOOL masters in entries with a complex unit: ", cplx];
Do[Module[{dvec = ConstantArray[0, n], Ay2},
    dvec[[m]] = 1;
    Ay2 = Table[Map[Together, Table[I^(dvec[[i]] - dvec[[j]]) Ay[[v, i, j]], {i, n}, {j, n}], {2}], {v, 3}];
    If[Length[Position[Ay2, _Complex]] < Length[Position[Ay, _Complex]], Ay = Ay2; pr["TOOL master ", m, " rescaled by i"]]],
  {m, cplx}];
gate["rational_in_y", CANONICA`Private`CheckRationality[Ay, yv]];
If[!gates["rational_in_y"], pr["TOOL non-rational heads: ", Complement[Union@Flatten[Reap[MapAll[Sow[Head[#]] &, Ay]]], {Integer, List, Plus, Power, Rational, Symbol, Times}], "; complex at ", Take[Position[Ay, _Complex], UpTo[10]]];
  Put[<|"Ay" -> Ay, "gates" -> gates|>, FileNameJoin[{out, "offdiag.m"}]]; pr["ALLCHECKS FAIL"]; Exit[]];
(* integrability at two exact regular points (same identity as CANONICA's symbolic CheckIntegrability, which multiplies
   the full symbolic matrices: most of the 4216 s of rv126's step) *)
tm["rational variables"];
Module[{dens = DeleteDuplicates[Denominator /@ DeleteCases[Flatten[Ay], 0]], regPt, pts2, dAt},
  regPt[] := Module[{pt}, While[True, pt = Join[Thread[yv -> {RandomInteger[{2, 97}]/RandomInteger[{2, 89}], -RandomInteger[{2, 97}]/RandomInteger[{2, 89}],
        RandomInteger[{2, 97}]/RandomInteger[{2, 89}]}], {eps -> RandomInteger[{2, 97}]/RandomInteger[{101, 197}]}]; If[FreeQ[dens /. pt, 0], Return[pt]]]];
  dAt[m_, x_, pt_] := D[m /. DeleteCases[pt, x -> _], x] /. pt; pts2 = Table[regPt[], {2}];
  gate["integrability_in_y", And @@ Flatten@Table[Together[dAt[Ay[[a]], yv[[b]], pt] - dAt[Ay[[b]], yv[[a]], pt] + (Ay[[a]] /. pt) . (Ay[[b]] /. pt)
      - (Ay[[b]] /. pt) . (Ay[[a]] /. pt)] === ConstantArray[0, {n, n}], {a, 3}, {b, a + 1, 3}, {pt, pts2}]]];
tm["integrability at points"];
sb = SectorBoundariesFromDE[Ay]; pr["TOOL sector boundaries: ", sb];
$ComputeParallel = True; $NParallelKernels = ToExpression[Environment["NSLOTS"]]; CANONICA`Private`StartKernels[];
alphabet = ExtractIrreducibles[Ay];
pr["TOOL alphabet (", Length[alphabet], ")"]; tm["alphabet"];
diagOK = Table[CheckEpsForm[ExtractDiagonalBlock[Ay, b], yv, alphabet], {b, sb}];
pr["TOOL diagonal blocks already in epsilon form (dlog in the alphabet): ", Count[diagOK, True], " of ", Length[sb], "; not: ", Pick[sb, diagOK, False]];
(* sector 1 *)
If[diagOK[[1]],
  trafo = IdentityMatrix[sb[[1, 2]]]; aPrev = Ay[[All, 1 ;; sb[[1, 2]], 1 ;; sb[[1, 2]]]],
  With[{r = TransformDiagonalBlock[Ay[[All, 1 ;; sb[[1, 2]], 1 ;; sb[[1, 2]]]], yv, VerbosityLevel -> 10]}, trafo = r[[1]]; aPrev = r[[2]]]];
(* diagonal step with the documented ansatz enlargement (CANONICA: TDeltaNumeratorDegree, TDeltaDenominatorDegree,
   default 0): smallest ansatz first; rv126 sector 15 had no solution at order ep^1 with the default *)
diagStep[a_] := Module[{r}, Do[r = TransformDiagonalBlock[a, yv, TDeltaNumeratorDegree -> n, TDeltaDenominatorDegree -> dd, VerbosityLevel -> 10];
    If[ListQ[r] && Length[r] >= 2, pr["TOOL diagonal ansatz: T numerator +", n, ", denominator +", dd]; Return[r, Module]], {dd, 0, 1}, {n, 0, 3}]; False];
maxSec = If[Environment["MAXSECTOR"] === $Failed, Length[sb], ToExpression[Environment["MAXSECTOR"]]];
shape[x_] := {Head[x], Length[x], Dimensions[x]};
(* guard after every CANONICA call: transformation = square matrix, system = 3 square matrices of the same size *)
okDE[trf_, a_] := MatrixQ[trf] && SquareMatrixQ[trf] && ListQ[a] && Length[a] === 3 && AllTrue[a, MatrixQ] && Dimensions[a][[2]] === Length[trf];
(* resume from the saved progress (sectors already reduced are never recomputed). The block lower-triangular DE makes the
   first m masters a closed subsystem, so the saved state is accepted only if trafo^-1 (A_m trafo - d trafo) equals the
   saved a exactly at a rational point, with A_m the upper-left m x m block of the current Ay. NORESUME=1 disables. *)
kStart = 2; progressFile = FileNameJoin[{out, "offdiag_progress.m"}];
If[FileExistsQ[progressFile] && Environment["NORESUME"] =!= "1",
  Module[{pg = Get[progressFile], m, pt, T, ok},
    m = Length[pg["trafo"]]; pt = Append[Thread[yv -> {3/7, -5/11, 2/13}], eps -> 3/101];
    ok = okDE[pg["trafo"], pg["a"]] && MemberQ[sb[[All, 2]], m];
    If[ok, T = pg["trafo"] /. pt;
      ok = AllTrue[Range[3], Function[j, Together[Inverse[T] . ((Ay[[j, 1 ;; m, 1 ;; m]] /. pt) . T - (D[pg["trafo"], yv[[j]]] /. pt)) - (pg["a"][[j]] /. pt)] === ConstantArray[0, {m, m}]]]];
    If[ok, trafo = pg["trafo"]; aPrev = pg["a"]; kStart = pg["sectorsDone"] + 1;
      pr["TOOL resumed after sector ", pg["sectorsDone"], " (", m, " masters), state verified"],
      pr["TOOL progress file present but not consistent with the current input; starting from sector 2"]]]];
Do[Module[{tm, aNew, trafoB, aB, bnds, r, e},
    tm = AbsoluteTime[];
    aNew = CalculateNexta[Ay, yv, sb, trafo, aPrev];   (* public CANONICA function *)
    bnds = sb[[k]];
    trafoB = CANONICA`Private`InsertBlockIntoIdentity[trafo, Length[aNew[[1]]], 1]; aB = aNew;
    If[!diagOK[[k]],
      Module[{d = diagStep[ExtractDiagonalBlock[aNew, bnds]], tb},
        If[d === False, pr["TOOL sector ", k, ": diagonal transformation failed"]; Break[]];
        tb = CANONICA`Private`InsertBlockIntoIdentity[d[[1]], Length[aNew[[1]]], bnds[[1]]];
        aB = TransformDE[aNew, yv, tb]; trafoB = trafoB . tb]];
    pr["TOOL k=", k, " aNew ", shape[aNew], " trafoB ", shape[trafoB]];
    If[!okDE[trafoB, aB], pr["TOOL sector ", k, ": next system malformed"]; Break[]];
    r = False;
    (* CANONICA paper (arXiv:1705.06252, Sec. 2.5): D-ansatz denominators come from b, numerators are monomials of total
       degree <= 3 + dN, dN = DDeltaNumeratorDegree; "for high enough dN" the solution is in the span. If dN = 4 fails,
       either no rational transformation exists or the ansatz misses denominators (arXiv:1611.01087): stop and inspect. *)
    Do[r = TransformOffDiagonalBlock[yv, sb, trafoB, aB, DDeltaNumeratorDegree -> dN, VerbosityLevel -> 10];
      If[ListQ[r] && Length[r] >= 2 && okDE[r[[1]], r[[2]]], pr["TOOL sector ", k, ": off-diagonal ansatz numerator degree 3+", dN]; Break[],
        pr["TOOL sector ", k, ": no solution with numerator degree 3+", dN]],
      {dN, 0, 4}];
    pr["TOOL k=", k, " off-diagonal result: Length ", Length[r], "; parts ", shape /@ r];
    If[!ListQ[r] || Length[r] < 2 || !okDE[r[[1]], r[[2]]], pr["TOOL sector ", k, ": off-diagonal transformation failed"];
      Put[<|"aNew" -> aNew, "trafoB" -> trafoB, "r" -> r|>, FileNameJoin[{out, "offdiag_debug.m"}]]; Break[]];
    e = TransformDlogToEpsForm[yv, sb, r[[1]], r[[2]], VerbosityLevel -> 10];
    If[!ListQ[e] || Length[e] < 2 || !okDE[e[[1]], e[[2]]], pr["TOOL sector ", k, ": dlog to epsilon form failed"];
      Put[<|"aNew" -> aNew, "trafoB" -> trafoB, "r" -> r, "e" -> e|>, FileNameJoin[{out, "offdiag_debug.m"}]]; Break[]];
    trafo = e[[1]]; aPrev = e[[2]];
    pr["TOOL sector ", k, " ", bnds, " done in ", Round[AbsoluteTime[] - tm], " s"];
    Put[<|"sectorsDone" -> k, "trafo" -> trafo, "a" -> aPrev|>, progressFile]], {k, kStart, maxSec}];
gate["all_sectors_done", Length[aPrev[[1]]] === n];
gate["eps_form_all_variables", Length[aPrev[[1]]] === n && CheckEpsForm[aPrev, yv, alphabet]];
Put[<|"k" -> kvec, "Tconst" -> Tc, "complexRescaled" -> cplx, "variables" -> yv, "change" -> par, "Ay" -> Ay, "trafo" -> trafo, "A" -> aPrev, "alphabet" -> alphabet, "gates" -> gates|>, FileNameJoin[{out, "offdiag.m"}]];
pr["TOOL fast linear solves: ", InputForm[CANONICA`Private`fastLssStats]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE offdiag2"];
