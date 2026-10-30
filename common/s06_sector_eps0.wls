(* s06 step 4c' (PLAN §12): canonical form of a sector from its maximal-cut DE by solving the eps^0 system exactly.
   Read from the equations (read_RR0043.txt): the maximal-cut DE of a d-factorizing basis is A = A0 + ep A1 (ep-free
   denominators). If T0 is a fundamental matrix of the eps^0 system, d T0 = A0 T0 (columns = maximal-cut solutions at
   ep = 0, i.e. the leading singularities), then A' = T0^-1 (A T0 - d T0) = ep T0^-1 A1 T0 is eps-factorized identically.
   Columns of T0: g = sqrt(h)^a V with h the letters having a half-integer coefficient in the d log fit of tr A0
   (s06_sector_charts.wl), a in {0,1}, and V RATIONAL: d V = (A0 - (a/2) d log h) V. V = P/Q with Q = (product of the
   letters of A0)^p and P polynomial of total degree <= D: linear equations for the coefficients of P, sampled at exact
   rational points (no ep, no other unknowns), solved exactly; every solution is verified symbolically. Ladder p = 0..2,
   D = 0..DMAX until n independent columns. Square roots stay as algebraic letters (decision D19): no charts.
   Gates: columns verified symbolically (d V - M V = 0), det T0 != 0, A linear in ep, A'/ep free of ep, A' has at most
   simple poles at every letter (Fuchsian; sqrt factors accounted for), integrability of A' at two exact points.
   Run: FAMILY=<family> SECTOR=<id> SECTOR_NMASTERS=<n> math -script common/s06_sector_eps0.wls   (EPS0_DMAX, default 8)
   Output: s06_result/sec/<id>/canon.m <|"T0", "V", "sqrtExponents", "roots", "A1t" (= T0^-1 A1 T0), "method" -> "eps0"|> *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_sector_charts.wl"];   (* dlogCoeffs, halfLetters *)
dm = Get[FileNameJoin[{out, "de_matrix.m"}]]; vars = dm["vars"]; n = Length[dm["masters"]];
ep = Symbol["ep"]; t0 = AbsoluteTime[];
A = Map[Together, dm["A"], {3}];
A0 = Map[Together, A /. ep -> 0, {3}]; A1 = Map[Together, (A - A0)/ep, {3}];
gate["linear_in_ep", FreeQ[A1, ep] && AllTrue[Flatten[A], FreeQ[Denominator[#], ep] &]];
If[!gates["linear_in_ep"], pr["TOOL A is not A0 + ep A1 (ep^2 or ep-dependent denominators): not handled by this step"];
  pr["ALLCHECKS FAIL"]; pr["DONE sector eps0"]; Exit[]];
lets = DeleteDuplicates@Select[Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[A0]], !FreeQ[#, Alternatives @@ vars] &];
H = halfLetters[A, vars, ep]; If[!ListQ[H], H = {}];
pr["TOOL sector ", Environment["SECTOR"], ": ", n, " masters; letters of A0 ", Length[lets], "; square roots needed (tr A0): ", InputForm[H]];
dmax = If[StringQ[Environment["EPS0_DMAX"]], ToExpression[Environment["EPS0_DMAX"]], 8];
monos[d_] := Union[Flatten[Table[Times @@ (vars^#) & /@ Select[Tuples[Range[0, k], 3], Total[#] == k &], {k, 0, d}]]];
dens0 = DeleteDuplicates[Denominator /@ DeleteCases[Flatten[A0], 0]];
randPt[] := Module[{pt}, While[True, pt = Thread[vars -> {RandomInteger[{2, 199}]/RandomInteger[{2, 97}], -RandomInteger[{2, 199}]/RandomInteger[{2, 97}],
       RandomInteger[{2, 199}]/RandomInteger[{2, 97}]}]; If[FreeQ[Together[Join[dens0, lets, H] /. pt], 0], Return[pt]]]];
(* rational solutions V of d V = M V, M_v = A0_v - (1/2) sum_h a_h d_v log h *)
ratSolutions[M_, Q_, d_] := Module[{phi = monos[d]/Q, K, dphi, npt, rows, ns, sols},
   K = Length[phi]; dphi = Table[Together[D[phi, v]], {v, vars}];
   npt = Ceiling[2 n K/(3 n)] + 6;
   rows = Flatten[Table[With[{pt = randPt[]}, With[{ph = phi /. pt, dph = dphi /. pt, Mp = M /. pt},
        Flatten[Table[Flatten[Table[If[i === j, dph[[v]], 0] - Mp[[v, i, j]] ph, {j, n}]], {v, 3}, {i, n}], 1]]], {npt}], 1];
   ns = NullSpace[rows];
   sols = (Partition[#, K] . phi) & /@ ns;
   Select[Map[Together, sols, {2}], Function[V, AllTrue[Range[3], Function[v, AllTrue[Together[D[V, vars[[v]]] - M[[v]] . V], # === 0 &]]]]]];
cols = {}; colsA = {};
Do[If[Length[cols] >= n, Break[]];
  Module[{M = Table[Map[Together, A0[[v]] - IdentityMatrix[n] Sum[a[[k]]/2 D[Log[H[[k]]], vars[[v]]], {k, Length[H]}], {2}], {v, 3}]},
    Do[If[Length[cols] >= n, Break[]];
      Module[{Q = Times @@ (lets^p), ss},
        ss = ratSolutions[M, Q, d];
        Do[With[{cand = Append[cols, s]}, If[MatrixRank[Transpose[cand] /. randPt[]] === Length[cand], cols = cand; colsA = Append[colsA, a]]], {s, ss}];
        If[ss =!= {}, pr["TOOL sqrt exponents ", a, ": p = ", p, ", degree ", d, ": ", Length[ss], " solution(s); columns now ", Length[cols]]]],
      {p, 0, 2}, {d, 0, dmax}]], {a, Tuples[{0, 1}, Length[H]]}];
pr["TOOL independent eps^0 solutions: ", Length[cols], " of ", n, " (", Round[AbsoluteTime[] - t0, 0.1], " s)"];
gate["fundamental_matrix_found", Length[cols] === n];
If[Length[cols] < n, pr["ALLCHECKS FAIL"]; pr["DONE sector eps0"]; Exit[]];
V = Transpose[cols];                                   (* rational part; T0 = V . diag(sqrt factors) *)
sq = Table[Times @@ (H^(colsA[[k]]/2)), {k, n}];        (* sqrt factor of column k *)
gate["det_nonzero", Together[Det[V /. randPt[]]] =!= 0];
Vi = Map[Together, Inverse[V], {2}];
W = Table[Map[Together, Vi . A1[[v]] . V, {2}], {v, 3}];   (* A'/ep = diag(sq)^-1 W diag(sq), entry (i,k): W_ik sq_k/sq_i *)
gate["eps_factorized", FreeQ[W, ep]];
(* Fuchsian: pole order of W_ik at each letter, minus the half-integer shift of sq_k/sq_i, at most 1 *)
poleOrd[e_, l_] := With[{fl = FactorList[Denominator[Together[e]]]}, Total[Cases[fl, {f_, m_} /; Together[f/l] === 1 || Together[f/l] === -1 :> m]]];
allLets = DeleteDuplicates@Join[lets, Select[Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[W]], !FreeQ[#, Alternatives @@ vars] &]];
fuchs = AllTrue[Flatten[Table[If[W[[v, i, k]] === 0, True, AllTrue[allLets, Function[l,
        poleOrd[W[[v, i, k]], l] - If[MemberQ[H, l], (colsA[[k]][[Position[H, l][[1, 1]]]] - colsA[[i]][[Position[H, l][[1, 1]]]])/2, 0] <= 1]]],
      {v, 3}, {i, n}, {k, n}]], TrueQ];
gate["simple_poles", fuchs];
(* integrability of A' = ep diag(sq)^-1 W diag(sq) at two exact rational points; the square roots there are exact algebraic
   numbers, the residual is reduced to 0 by RootReduce *)
dAt[m_, x_, pt_] := D[m /. DeleteCases[pt, x -> _], x] /. pt;
Ap = Table[Map[Together, ep DiagonalMatrix[1/sq] . W[[v]] . DiagonalMatrix[sq], {2}], {v, 3}];
pts2 = Table[Append[randPt[], ep -> RandomInteger[{2, 97}]/RandomInteger[{101, 197}]], {2}];
gate["integrability", And @@ Flatten@Table[AllTrue[Flatten[RootReduce[Together[dAt[Ap[[a]], vars[[b]], pt] - dAt[Ap[[b]], vars[[a]], pt] + (Ap[[a]] /. pt) . (Ap[[b]] /. pt) - (Ap[[b]] /. pt) . (Ap[[a]] /. pt)]]], # === 0 &],
    {a, 3}, {b, a + 1, 3}, {pt, pts2}]];
Put[<|"sector" -> Environment["SECTOR"], "masters" -> dm["masters"], "vars" -> vars, "method" -> "eps0", "roots" -> H, "sqrtExponents" -> colsA,
    "V" -> V, "sqrtFactors" -> sq, "W" -> W, "A" -> Ap, "status" -> If[H === {}, "rational", "algebraic"], "Gates" -> gates|>, FileNameJoin[{out, "canon.m"}]];
pr["TOOL done in ", Round[AbsoluteTime[] - t0, 0.1], " s"];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE sector eps0"];
