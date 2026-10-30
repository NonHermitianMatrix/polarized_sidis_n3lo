(* s06 step 2h: epsilon^0 removal (Magnus-type, arXiv:1401.2979) on the triangular sectors of rr129 (d-factorizing basis,
   Q2 = 1), in s, t, w simultaneously. A0 = A|ep=0. For each diagonal block whose A0 is lower-triangular:
   T_ii = Exp[potential of A0_ii] (closed 1-form, integrated by Mathematica), then, in an order of the sector's masters
   in which A0 is triangular (topological sort; Kira's order may be the reverse), the entries below the diagonal
   T_ij from dT_ij = sum_k A0_ik T_kj (forward substitution, integrals of closed 1-forms).
   Gate: after A -> T^-1 (A T - dT), the ep=0 part of every treated diagonal block vanishes for all three variables.
   Also listed: the ep-only denominator factors of the transformed A (for the constant-rescaling step).
   Correction 2026-10-22: a canonical basis needs an ALGEBRAIC T. An entry is accepted only if its potential is free of
   Log, ArcTanh, ... ; a coupling whose potential is a logarithm is left in A (its eps^0 part is then removed by the
   eps-power rescaling of s06_eps_normalize.wls). The first version accepted ArcTanh entries in sector {7..11}. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];   (* famName, out, ... *)
tStart = AbsoluteTime[]; tm[label_] := pr["TIME ", label, " ", Round[AbsoluteTime[] - tStart, 0.1], " s"];   (* phase timings *)
dm = Get[FileNameJoin[{out, "de_matrix.m"}]];
(* master order = sub-sectors first (fewer lines first, then Kira's sector number, then the given order); a basis from
   findFactorizedBasis may list the top sector first (rr154). The order is a convention of the DE: if it differs,
   de_matrix.m is rewritten permuted (original kept as de_matrix_unsorted.m; U rows and replacement positions of a
   repaired basis permuted alike), so every later step and the end-to-end check use the same order. *)
Module[{ix = dm["masters"][[All, 2]], key, perm},
  key = Table[{Count[ix[[i]], _?Positive], FromDigits[Reverse[Boole[# > 0] & /@ ix[[i]]], 2], i}, {i, Length[ix]}];
  perm = Ordering[key];
  If[perm =!= Range[Length[ix]],
    If[!FileExistsQ[FileNameJoin[{out, "de_matrix_unsorted.m"}]], CopyFile[FileNameJoin[{out, "de_matrix.m"}], FileNameJoin[{out, "de_matrix_unsorted.m"}]]];
    dm["masters"] = dm["masters"][[perm]]; dm["A"] = dm["A"][[All, perm, perm]];
    If[KeyExistsQ[dm, "U"], dm["U"] = dm["U"][[perm]]];
    If[KeyExistsQ[dm, "replacements"], dm["replacements"] = ({First@FirstPosition[perm, #[[1]]], #[[2]], #[[3]]} &) /@ dm["replacements"]];
    Put[dm, FileNameJoin[{out, "de_matrix.m"}]];
    pr["TOOL masters reordered sub-sectors first (de_matrix.m rewritten; original de_matrix_unsorted.m)"]]];
A = dm["A"]; vars = dm["vars"]; n = Length[dm["masters"]];
(* sectors: masters with the same set of positive indices, in Kira's order (sub-sectors first); gates: each sector is one
   contiguous run of masters, and A is block lower-triangular in this order *)
secOf = Flatten[Position[#[[2]], _?Positive]] & /@ dm["masters"];
blocks = Range @@@ (({First[#], Last[#]} &) /@ (Flatten /@ Map[Position[secOf, #] &, DeleteDuplicates[secOf]]));
gate["sectors_contiguous", Total[Length /@ blocks] === n && Flatten[blocks] === Range[n]];
gate["block_lower_triangular", AllTrue[Flatten@Table[If[Min[bj] > Max[bi], Flatten[A[[All, bi, bj]]], {0}], {bi, blocks}, {bj, blocks}], # === 0 &]];
pr["TOOL sectors: ", Length[blocks], "; sizes ", Length /@ blocks];
(* the eps^0 part needs A finite at ep = 0: no denominator factor may vanish there *)
(* the eps^0 part needs A finite at ep = 0. Poles at ep = 0 off the diagonal are removed by the constant rescaling
   M_i -> ep^k_i M_i (A -> D A D^-1, D = diag(ep^k)), with k_i - k_j >= -ord_ij for every nonzero entry (ord = lowest
   power of ep at 0): least solution k >= 0 by relaxation; infeasible (pole on the diagonal or in a cycle) -> stop.
   The rescaling is folded into T at the end (T = D^-1 T'), Ain stays the unrescaled matrix. *)
loL[e_] := If[e === 0, Infinity, With[{x = Together[e]}, Exponent[Numerator[x], ep, Min] - Exponent[Denominator[x], ep, Min]]];
ordA = Table[Min[loL /@ A[[All, i, j]]], {i, n}, {j, n}];
kEp = ConstantArray[0, n]; nz = Select[Tuples[{Range[n], Range[n]}], ordA[[#[[1]], #[[2]]]] =!= Infinity &];
Do[If[!AnyTrue[nz, ordA[[#[[1]], #[[2]]]] + kEp[[#[[1]]]] - kEp[[#[[2]]]] < 0 &], Break[]];
  Scan[If[ordA[[#[[1]], #[[2]]]] + kEp[[#[[1]]]] - kEp[[#[[2]]]] < 0, kEp[[#[[1]]]] = kEp[[#[[2]]]] - ordA[[#[[1]], #[[2]]]]] &, nz], {n + 1}];
gate["A_finite_at_ep0_after_rescaling", !AnyTrue[nz, ordA[[#[[1]], #[[2]]]] + kEp[[#[[1]]]] - kEp[[#[[2]]]] < 0 &]];
pr["TOOL ep rescaling of the masters (powers k_i, nonzero only): ", Select[Transpose[{Range[n], kEp}], #[[2]] =!= 0 &]];
If[!gates["A_finite_at_ep0_after_rescaling"], pr["ALLCHECKS FAIL"]; pr["DONE eps0"]; Exit[]];
Dm = DiagonalMatrix[ep^kEp]; Dinv = DiagonalMatrix[ep^-kEp];
A = Table[Map[Together, Dm . A[[v]] . Dinv, {2}], {v, Length[A]}];
A0 = A /. ep -> 0;
(* potential of a closed 1-form in the current variables vars; returns $Failed if not closed *)
(* exact fast path: form = sum_l c_l dlog(l) over the irreducible denominator factors l with constant c_l (linear equations
   for the c_l after clearing denominators; no integration). Otherwise Integrate with a time limit; RootSum/Root (the
   integrand is not d log of letters plus a rational function) or a timeout gives $Failed = not algebraic. *)
dlogFit[form_] := Module[{x = vars, ls, c, eqs, sol},
   ls = DeleteDuplicates@Select[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ form], !FreeQ[#, Alternatives @@ x] &];
   If[ls === {}, Return[If[AllTrue[form, Together[#] === 0 &], 0, $Failed]]];
   eqs = Flatten@Table[CoefficientRules[Numerator[Together[form[[v]] - Sum[c[l] D[ls[[l]], x[[v]]]/ls[[l]], {l, Length[ls]}]]], x][[All, 2]], {v, Length[x]}];
   sol = Solve[Thread[eqs == 0], Table[c[l], {l, Length[ls]}]];
   If[sol === {}, $Failed, (Total[Table[c[l] Log[ls[[l]]], {l, Length[ls]}]] /. First[sol]) /. c[_] -> 0]];
potential[form_] := Module[{p, x = vars, f = dlogFit[form]},
   If[f =!= $Failed, Return[f]];
   p = TimeConstrained[Module[{q}, q = Integrate[form[[1]], x[[1]]]; q = q + Integrate[Together[form[[2]] - D[q, x[[2]]]], x[[2]]];
       q + Integrate[Together[form[[3]] - D[q, x[[3]]]], x[[3]]]], 300, $Failed];
   If[p === $Failed || !FreeQ[p, RootSum | Root | Integrate], Return[$Failed]];
   If[Together[(D[p, #] & /@ x) - form] === {0, 0, 0}, p, $Failed]];
(* square roots first, so that every later step (Libra, CANONICA) works with rational functions: a diagonal potential
   with a half-integer multiple of Log[r] means sqrt(r). One radicand r, linear in a variable v (s, t, w in that order):
   Solve[r == u^2, v] (sqrt(r) = u), rewrite A by the chain rule and continue in the new variables. Otherwise stop (R36). *)
par = {};
(* only masters of sectors whose eps^0 block is triangular after reordering (or single) have a normalization as their
   diagonal entry; in other sectors a single diagonal entry means nothing (half-integers there are no roots) *)
triPre = Flatten@Select[blocks, Function[ii, Module[{e = Flatten[Table[If[i =!= k && AnyTrue[Range[3], Function[v, Together[A0[[v, i, k]]] =!= 0]],
      DirectedEdge[k, i], Nothing], {i, ii}, {k, ii}]]}, e === {} || AcyclicGraphQ[Graph[ii, e]]]]];
radicands = DeleteDuplicates[Factor /@ Cases[Table[With[{p = potential[A0[[All, i, i]]]}, If[p === $Failed, 1, PowerExpand[Exp[p]]]], {i, triPre}],
    Power[r_, _Rational] :> r, Infinity]];
pr["TOOL square-root radicands of the diagonal normalizations: ", InputForm[radicands]];
Which[radicands === {}, Null,
  Length[radicands] === 1 && AnyTrue[vars, Exponent[radicands[[1]], #] === 1 &],
    With[{v = SelectFirst[vars, Exponent[radicands[[1]], #] === 1 &]}, par = First[Solve[radicands[[1]] == u^2, v]];
      A = Table[Map[Together, Sum[(A[[i]] /. par) D[vars[[i]] /. par, (vars /. v -> u)[[j]]], {i, 3}], {2}], {j, 3}];
      vars = vars /. v -> u; A0 = A /. ep -> 0],
  True, pr["TOOL roots not handled automatically: ", InputForm[radicands]]; pr["ALLCHECKS FAIL"]; Exit[]];
gate["root_equals_u_squared", radicands === {} || Together[radicands[[1]] /. par] === u^2];
gate["rational_variables", FreeQ[A, Power[_, _Rational]]];
pr["TOOL variables ", vars, "; change ", InputForm[par]];
alg[e_] := FreeQ[e, Log | ArcTanh | ArcTan | ArcCoth | ArcCot | ArcSinh | ArcSin | ArcCosh | ArcCos | PolyLog];
logCouplings = {};
(* an order of the masters of a sector in which A0 is lower-triangular for s, t and w: topological sort of the graph with
   an edge k -> i whenever A0[i,k] =!= 0 (row i depends on master k). $Failed if the couplings form a cycle (then Lee). *)
order[ii_] := Module[{edges = Flatten[Table[If[i =!= k && AnyTrue[Range[3], Function[v, Together[A0[[v, i, k]]] =!= 0]], DirectedEdge[k, i], Nothing], {i, ii}, {k, ii}]], g},
   If[edges === {}, ii, g = Graph[ii, edges]; If[AcyclicGraphQ[g], TopologicalSort[g], $Failed]]];
ord = AssociationMap[order, blocks];
tri = Select[blocks, ListQ[ord[#]] &];
pr["TOOL sectors with triangular eps^0 part (after reordering): ", Length[tri], " of ", Length[blocks], "; reordered: ", Select[tri, ord[#] =!= # &]];
pr["TOOL triangular-A0 blocks: ", Length[tri], " of ", Length[blocks]];
T = IdentityMatrix[n];
Do[Module[{ok = True, oi = ord[ii], pos},
    pos = AssociationThread[oi, Range[Length[oi]]];
    Do[With[{p = potential[A0[[All, i, i]]]}, If[p === $Failed || !alg[PowerExpand[Exp[p]]], ok = False, T[[i, i]] = PowerExpand[Exp[p]]]], {i, ii}];
    (* strictly lower entries, column by column: dT_ij = A0_ii T_ij + sum_{j<=k<i} A0_ik T_kj  ->  with T_ii known,
       write T_ij = T_ii u_ij, du_ij = T_ii^-1 sum_{k<i} A0_ik T_kj *)
    Do[If[a > b, Module[{i = oi[[a]], j = oi[[b]], src, u},
        src = Table[Together[Sum[A0[[v, i, k]] T[[k, j]], {k, Select[oi, pos[#] < pos[i] && pos[#] >= pos[j] &]}] / T[[i, i]]], {v, 3}];
        u = If[src === {0, 0, 0}, 0, potential[src]];
        Which[u === $Failed, ok = False,
          !alg[u], AppendTo[logCouplings, {i, j}],
          True, T[[i, j]] = Together[T[[i, i]] u]]]], {a, Length[ii]}, {b, Length[ii]}];
    pr["TOOL block ", ii, " transformation found: ", ok, "  diag: ", InputForm[Diagonal[T][[ii]]]]], {ii, tri}];
Ti = Inverse[T];
An = Table[Map[Together, Ti . (A[[v]] . T - D[T, vars[[v]]])], {v, 3}];
pr["TOOL couplings inside sectors with logarithmic potential: ", logCouplings];
(* such a coupling is removed later by M_i -> ep^k_i M_i only if integers k exist with k_i - k_j + ord_ij >= 1 for every
   nonzero entry of the sector; otherwise the sector goes to the Lee step (s06_2x2_lee.wls) *)
needLee = Select[tri, Function[ii, Module[{o = Table[Min[loL /@ An[[All, i, j]]], {i, ii}, {j, ii}], nzl},
     nzl = Select[Tuples[{Range[Length[ii]], Range[Length[ii]]}], o[[#[[1]], #[[2]]]] =!= Infinity &];
     FindInstance[(kk[#[[1]]] - kk[#[[2]]] + o[[#[[1]], #[[2]]]] >= 1) & /@ nzl, Table[kk[i], {i, Length[ii]}], Integers] === {}]]];
pr["TOOL triangular sectors whose remaining couplings need the Lee step: ", needLee];
gate["T_algebraic", alg[T]];
gate["eps0_diagonal_removed_on_triangular_blocks", AllTrue[tri, Function[ii, AllTrue[Range[3], Function[v, AllTrue[Together[Diagonal[An[[v, ii, ii]]] /. ep -> 0], # === 0 &]]]]]];
(* integrability is preserved by any gauge transformation; check at a point as a guard on the algebra *)
pt = Append[Thread[vars -> {3/7, -5/11, 2/13}], ep -> 3/101];
dAt[m_, x_, pt_] := D[m /. DeleteCases[pt, x -> _], x] /. pt;   (* derivative at the point: other variables fixed first *)
gate["integrability_after", And @@ Flatten@Table[Together[dAt[An[[a]], vars[[b]], pt] - dAt[An[[b]], vars[[a]], pt] + (An[[a]] /. pt) . (An[[b]] /. pt) - (An[[b]] /. pt) . (An[[a]] /. pt)] === ConstantArray[0, {n, n}], {a, 3}, {b, a + 1, 3}]];
epsFacs = DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[An]];
pr["TOOL ep-only denominator factors: ", InputForm[Select[epsFacs, !FreeQ[#, ep] && FreeQ[#, Alternatives @@ vars] &]]];
pr["TOOL algebraic entries (contain Sqrt): ", Count[Flatten[An], e_ /; !FreeQ[e, Power[_, 1/2 | -1/2]]]];
Put[<|"vars" -> vars, "change" -> par, "Ain" -> Table[Map[Together, Dinv . A[[v]] . Dm, {2}], {v, 3}], "T" -> Together[Dinv . T], "epPowers" -> kEp, "blocks" -> blocks, "triangularBlocks" -> tri, "needLee" -> needLee, "A" -> An, "gates" -> gates|>, FileNameJoin[{out, "eps0.m"}]];
tm["total"]; pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE eps0"];
