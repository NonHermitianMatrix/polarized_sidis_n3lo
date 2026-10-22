(* s06 step 2h: epsilon^0 removal (Magnus-type, arXiv:1401.2979) on the triangular sectors of rr129 (d-factorizing basis,
   Q2 = 1), in s, t, w simultaneously. A0 = A|ep=0. For each diagonal block whose A0 is lower-triangular:
   T_ii = Exp[potential of A0_ii] (closed 1-form, integrated by Mathematica), then the strictly lower entries
   T_ij from dT_ij = sum_k A0_ik T_kj (forward substitution, integrals of closed 1-forms).
   Gate: after A -> T^-1 (A T - dT), the ep=0 part of every treated diagonal block vanishes for all three variables.
   Also listed: the ep-only denominator factors of the transformed A (for the constant-rescaling step). *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
dm = Get[FileNameJoin[{out, "de_matrix_ffb.m"}]]; A = dm["A"]; vars = dm["vars"]; n = Length[dm["masters"]];
blocks = Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"];
A0 = A /. ep -> 0;
(* potential of a closed 1-form {fs, ft, fw}; returns $Failed if not closed *)
potential[form_] := Module[{p},
   p = Integrate[form[[1]], s]; p = p + Integrate[Together[form[[2]] - D[p, t]], t]; p = p + Integrate[Together[form[[3]] - D[p, w]], w];
   If[Together[(D[p, #] & /@ vars) - form] === {0, 0, 0}, p, $Failed]];
tri = Select[blocks, Function[ii, AllTrue[Range[3], Function[v, AllTrue[Flatten@Table[If[k > i, A0[[v, ii[[i]], ii[[k]]]], 0], {i, Length[ii]}, {k, Length[ii]}], # === 0 &]]]]];
pr["TOOL triangular-A0 blocks: ", Length[tri], " of ", Length[blocks]];
T = IdentityMatrix[n];
Do[Module[{ok = True},
    Do[With[{p = potential[A0[[All, i, i]]]}, If[p === $Failed, ok = False, T[[i, i]] = PowerExpand[Exp[p]]]], {i, ii}];
    (* strictly lower entries, column by column: dT_ij = A0_ii T_ij + sum_{j<=k<i} A0_ik T_kj  ->  with T_ii known,
       write T_ij = T_ii u_ij, du_ij = T_ii^-1 sum_{k<i} A0_ik T_kj *)
    Do[If[ii[[a]] > ii[[b]], Module[{i = ii[[a]], j = ii[[b]], src, u},
        src = Table[Together[Sum[A0[[v, i, k]] T[[k, j]], {k, Select[ii, # < i && # >= j &]}] / T[[i, i]]], {v, 3}];
        u = If[src === {0, 0, 0}, 0, potential[src]];
        If[u === $Failed, ok = False, T[[i, j]] = Together[T[[i, i]] u]]]], {a, Length[ii]}, {b, Length[ii]}];
    pr["TOOL block ", ii, " transformation found: ", ok, "  diag: ", InputForm[Diagonal[T][[ii]]]]], {ii, tri}];
Ti = Inverse[T];
An = Table[Map[Together, Ti . (A[[v]] . T - D[T, vars[[v]]])], {v, 3}];
gate["eps0_removed_on_triangular_blocks", AllTrue[tri, Function[ii, AllTrue[Range[3], Function[v, AllTrue[Flatten[Together[An[[v, ii, ii]] /. ep -> 0]], # === 0 &]]]]]];
(* integrability is preserved by any gauge transformation; check at a point as a guard on the algebra *)
pt = {s -> 3/7, t -> -5/11, w -> 2/13, ep -> 3/101};
gate["integrability_after", And @@ Flatten@Table[Together[(D[An[[a]], vars[[b]]] /. pt) - (D[An[[b]], vars[[a]]] /. pt) + (An[[a]] /. pt) . (An[[b]] /. pt) - (An[[b]] /. pt) . (An[[a]] /. pt)] === ConstantArray[0, {n, n}], {a, 3}, {b, a + 1, 3}]];
epsFacs = DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[An]];
pr["TOOL ep-only denominator factors: ", InputForm[Select[epsFacs, !FreeQ[#, ep] && FreeQ[#, s | t | w] &]]];
pr["TOOL algebraic entries (contain Sqrt): ", Count[Flatten[An], e_ /; !FreeQ[e, Power[_, 1/2 | -1/2]]]];
Put[<|"T" -> T, "triangularBlocks" -> tri, "A" -> An, "gates" -> gates|>, FileNameJoin[{out, "eps0_ffb.m"}]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE eps0"];
