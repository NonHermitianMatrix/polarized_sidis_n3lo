(* s06 step 2n (version 2): as s06_offdiag.wls up to the rational system in y1..y3, then a sector recursion with CANONICA's
   own functions that SKIPS the diagonal transformation for blocks already in epsilon form (CheckEpsForm per block);
   attempt 2 of s06_offdiag.wls spent > 25 min re-deriving sector 7's diagonal block, which was already canonical.
   Original description: couplings between sectors (off-diagonal blocks) of rr129, the last stage of Lee's algorithm.
   Input: assemble_ffb.m (every diagonal block vanishes at ep = 0). inspect_eps_orders_ffb.txt showed that the couplings
   into the two-master sectors have mixed eps dependence, so they need T_IJ(kinematics, ep), not constant rescalings.
   (1) M_i -> ep^k_i M_i with the k of least total excess over order 1 (integer optimization, as in the inspection);
   (2) per diagonal block: if A_II/ep still depends on ep, constant Libra FactorDependence on that block;
       gate: every diagonal block = ep S_I with S_I ep-independent;
   (3) rewrite in the RationalizeRoots variables y1..y3 (sqrt(P) rational there; gate: no Sqrt left; integrability);
   (4) CANONICA 1.0.3 RecursivelyTransformSectors (diagonal blocks already canonical, so it works on the off-diagonal
       blocks), VerbosityLevel 10; gate CheckEpsForm. Output: offdiag_ffb.m *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result"; vars = {s, t, w};
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
An = Get[FileNameJoin[{out, "assemble_ffb.m"}]]["A"]; n = Length[An[[1]]];
blocks = Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"];
lo[e_] := If[e === 0, Infinity, With[{x = Together[e]}, Exponent[Numerator[x], ep, Min] - Exponent[Denominator[x], ep, Min]]];
ord = Table[Min[lo /@ An[[All, i, j]]], {i, n}, {j, n}];
nz = Select[Flatten[Table[{i, j}, {i, n}, {j, n}], 1], ord[[#[[1]], #[[2]]]] =!= Infinity &];
res = Minimize[{Total[(kk[#[[1]]] - kk[#[[2]]] + ord[[#[[1]], #[[2]]]] - 1) & /@ nz],
    Join[(kk[#[[1]]] - kk[#[[2]]] + ord[[#[[1]], #[[2]]]] >= 1) & /@ nz, {kk[1] == 0}, Table[-10 <= kk[i] <= 10, {i, n}]]}, Table[kk[i], {i, n}], Integers];
kvec = Table[kk[i], {i, n}] /. res[[2]]; pr["TOOL k_i: ", kvec, " (total excess ", res[[1]], ")"];
A1 = Table[Map[Together, Table[ep^(kvec[[i]] - kvec[[j]]) An[[v, i, j]], {i, n}, {j, n}], {2}], {v, 3}];
gate["vanishes_at_ep0", AllTrue[Flatten[A1 /. ep -> 0], # === 0 &]];
Tc = IdentityMatrix[n];
Do[If[!FreeQ[Together[A1[[All, ii, ii]]/ep], ep],
    Module[{T3 = Quiet[FactorDependence[Together[A1[[#, ii, ii]]/ep] & /@ Range[3], ep, 1/3] /. _C -> 1]},
      If[MatrixQ[T3] && Quiet[Det[T3]] =!= 0, Tc[[ii, ii]] = T3]; pr["TOOL block ", ii, " constant eps transformation: ", InputForm[T3]]]], {ii, blocks}];
Tci = Map[Together, Inverse[Tc], {2}];
A2 = Table[Map[Together, Tci . A1[[v]] . Tc, {2}], {v, 3}];
gate["diagonal_blocks_eps_form", AllTrue[blocks, Function[ii, AllTrue[Range[3], Function[v, FreeQ[Together[A2[[v, ii, ii]]/ep], ep] && AllTrue[Flatten[A2[[v, ii, ii]] /. ep -> 0], # === 0 &]]]]]];
(* (3) rational variables *)
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/CANONICA/src/CANONICA.m"];
par = First[Get[FileNameJoin[{out, "roots.m"}]]["parametrizations"][[1, 2]]] /. t[i_Integer] :> Symbol["y" <> ToString[i]];
yv = {y1, y2, y3};
rat[e_] := Together[PowerExpand[Factor[e]]];
Ay = Table[Map[rat, Sum[(A2[[i]] /. par) D[vars[[i]] /. par, yv[[j]]], {i, 3}], {2}] /. ep -> eps, {j, 3}];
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
  Put[<|"Ay" -> Ay, "gates" -> gates|>, FileNameJoin[{out, "offdiag_ffb.m"}]]; pr["ALLCHECKS FAIL"]; Exit[]];
gate["integrability_in_y", CheckIntegrability[Ay, yv]];
sb = SectorBoundariesFromDE[Ay]; pr["TOOL sector boundaries: ", sb];
$ComputeParallel = True; $NParallelKernels = ToExpression[Environment["NSLOTS"]]; CANONICA`Private`StartKernels[];
alphabet = ExtractIrreducibles[Ay];
pr["TOOL alphabet (", Length[alphabet], ")"];
diagOK = Table[CheckEpsForm[ExtractDiagonalBlock[Ay, b], yv, alphabet], {b, sb}];
pr["TOOL diagonal blocks already in epsilon form (dlog in the alphabet): ", Count[diagOK, True], " of ", Length[sb], "; not: ", Pick[sb, diagOK, False]];
(* sector 1 *)
If[diagOK[[1]],
  trafo = IdentityMatrix[sb[[1, 2]]]; aPrev = Ay[[All, 1 ;; sb[[1, 2]], 1 ;; sb[[1, 2]]]],
  With[{r = TransformDiagonalBlock[Ay[[All, 1 ;; sb[[1, 2]], 1 ;; sb[[1, 2]]]], yv, VerbosityLevel -> 10]}, trafo = r[[1]]; aPrev = r[[2]]]];
Do[Module[{tm, aNew, trafoB, aB, bnds, r, e},
    tm = AbsoluteTime[];
    aNew = CANONICA`Private`CalculateNexta[Ay, yv, sb, trafo, aPrev];
    bnds = sb[[k]];
    trafoB = CANONICA`Private`InsertBlockIntoIdentity[trafo, Length[aNew[[1]]], 1]; aB = aNew;
    If[!diagOK[[k]],
      Module[{d = TransformDiagonalBlock[ExtractDiagonalBlock[aNew, bnds], yv, VerbosityLevel -> 10], tb},
        If[d === False, pr["TOOL sector ", k, ": diagonal transformation failed"]; Break[]];
        tb = CANONICA`Private`InsertBlockIntoIdentity[d[[1]], Length[aNew[[1]]], bnds[[1]]];
        aB = TransformDE[aNew, yv, tb]; trafoB = trafoB . tb]];
    r = TransformOffDiagonalBlock[yv, sb, trafoB, aB, VerbosityLevel -> 10];
    If[r[[1]] === False, pr["TOOL sector ", k, ": off-diagonal transformation failed"]; Break[]];
    e = TransformDlogToEpsForm[yv, sb, r[[1]], r[[2]], VerbosityLevel -> 10];
    If[e[[1]] === False, pr["TOOL sector ", k, ": dlog to epsilon form failed"]; Break[]];
    trafo = e[[1]]; aPrev = e[[2]];
    pr["TOOL sector ", k, " ", bnds, " done in ", Round[AbsoluteTime[] - tm], " s"];
    Put[<|"sectorsDone" -> k, "trafo" -> trafo, "a" -> aPrev|>, FileNameJoin[{out, "offdiag2_progress_ffb.m"}]]], {k, 2, Length[sb]}];
gate["all_sectors_done", Length[aPrev[[1]]] === n];
gate["eps_form_all_variables", Length[aPrev[[1]]] === n && CheckEpsForm[aPrev, yv, alphabet]];
Put[<|"k" -> kvec, "Tconst" -> Tc, "complexRescaled" -> cplx, "variables" -> yv, "change" -> par, "Ay" -> Ay, "trafo" -> trafo, "A" -> aPrev, "alphabet" -> alphabet, "gates" -> gates|>, FileNameJoin[{out, "offdiag2_ffb.m"}]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE offdiag2"];
