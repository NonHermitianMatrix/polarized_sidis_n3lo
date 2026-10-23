(* s06 step 2n (diagnostic, R36/R39): the exact equations CANONICA fails on at sector 12 ({16,17}).
   Same preparation as s06_offdiag2.wls (rational system in (u,t,w)); loads the saved state after sector 11
   (snapshot of offdiag2_progress_ffb.m), forms the next system with CalculateNexta and prints the coupling block
   b = rows 16-17, columns 1-15, for u, t, w: factored entries, denominator factors vs the alphabet, their maximal powers,
   eps-orders, and CANONICA's CalculateDlogForm of b/eps. Output: s06_result/inspect_sector12_ffb.txt *)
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
(* Variables in which sqrt(P) is rational. RationalizeRoots' y1..y3 give P = -q^2, so sqrt(P) = i q and the odd letters
   a +- sqrt(P) become complex (inspect_sector7_ffb.txt: entries y3/((y1-1)^2 + y3^2)); CANONICA needs letters over Q.
   P = (1-w)^2 - 4 s t is linear in s: Solve[P == u^2, s] gives (s, t, w) -> (u, t, w) with sqrt(P) = u. *)
par = First[Solve[(1 - w)^2 - 4 s t == u^2, s]];
yv = {u, t, w};
gate["P_equals_u_squared", Together[((1 - w)^2 - 4 s t) /. par] === u^2];
pr["TOOL change of variables: ", InputForm[par]];
rat[e_] := Together[PowerExpand[Factor[e]]];
Ay = Table[Map[rat, Sum[(A2[[i]] /. par) D[vars[[i]] /. par, yv[[j]]], {i, 3}] /. Sqrt[u^2] -> u, {2}] /. ep -> eps, {j, 3}];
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
alphabet = ExtractIrreducibles[Ay];
pg = Get["/u/scratch/r/rushil/polarized_sidis_n3lo_work/progress_k11_snapshot.m"];
pr["TOOL snapshot after sector ", pg["sectorsDone"]];
aNew = CalculateNexta[Ay, yv, sb, pg["trafo"], pg["a"]];
pr["TOOL next system dims ", Dimensions[aNew]];
b = aNew[[All, 16 ;; 17, 1 ;; 15]];
f = OpenWrite[FileNameJoin[{out, "inspect_sector12_ffb.txt"}], PageWidth -> 250]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
w2["alphabet (", ToString[Length[alphabet]], "): ", ToString[InputForm[alphabet]]];
w2["diagonal block 12 (rows/cols 16-17), factored:"]; Do[w2["  A_", ToString[yv[[v]]], " = ", ToString[InputForm[Map[Factor, aNew[[v, 16 ;; 17, 16 ;; 17]], {2}]]]], {v, 3}];
lo[e_] := If[e === 0, Infinity, With[{x = Together[e]}, Exponent[Numerator[x], eps, Min] - Exponent[Denominator[x], eps, Min]]];
w2["\nlowest eps power per entry of b (rows 16,17; columns 1..15), min over u,t,w:"];
Do[w2["  row ", ToString[15 + r], ": ", ToString[Table[Min[lo /@ b[[All, r, c]]], {c, 15}]]], {r, 2}];
dens = DeleteDuplicates@Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[b]];
kin = Select[dens, !FreeQ[#, u | t | w] &];
w2["\ndenominator factors of b with kinematics: ", ToString[InputForm[kin]]];
w2["  not in the alphabet: ", ToString[InputForm[Select[kin, Function[d, NoneTrue[alphabet, Together[d - #] === 0 || Together[d + #] === 0 &]]]]]];
maxpow = Table[{d, Max[Cases[FactorList[Denominator[Together[#]]] & /@ Flatten[b], {d, p_} :> p, {2}]]}, {d, kin}];
w2["  maximal powers: ", ToString[InputForm[maxpow]]];
w2["\nb entries (factored):"];
Do[If[b[[v, r, c]] =!= 0, w2["  A_", ToString[yv[[v]]], "[", ToString[15 + r], ",", ToString[c], "] = ", ToString[InputForm[Factor[b[[v, r, c]]]]]]], {v, 3}, {r, 2}, {c, 15}];
dl = Quiet[CalculateDlogForm[Map[Together[#/eps] &, b, {3}], yv, alphabet]];
w2["\nCalculateDlogForm of b/eps: ", If[dl === False, "False (not a combination of dlogs of the alphabet)", ToString[InputForm[Map[Factor, dl, {3}]]]]];
Close[f]; pr["DONE inspect sector 12"];
