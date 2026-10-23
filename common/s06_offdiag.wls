(* s06 step 2n: couplings between sectors (off-diagonal blocks) of rr129, the last stage of Lee's algorithm.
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
$ComputeParallel = True; $NParallelKernels = ToExpression[Environment["NSLOTS"]];
cres = RecursivelyTransformSectors[Ay, yv, sb, {1, Length[sb]}, VerbosityLevel -> 10];
gate["eps_form_all_variables", CheckEpsForm[cres[[2]], yv, ExtractIrreducibles[Ay]]];
Put[<|"k" -> kvec, "Tconst" -> Tc, "complexRescaled" -> cplx, "variables" -> yv, "change" -> par, "Ay" -> Ay, "canonica" -> cres, "gates" -> gates|>, FileNameJoin[{out, "offdiag_ffb.m"}]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE offdiag"];
