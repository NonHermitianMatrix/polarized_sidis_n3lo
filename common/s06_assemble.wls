(* s06 step 2l: combine the transformations found so far for rr129 (d-factorizing basis) into one 29x29 T and apply it:
   T = T_eps0 (s06_eps0_removal.wls: 15 triangular sectors) . T_2x2 (s06_2x2_lee.wls: five two-master sectors, embedded).
   Gates: every diagonal block of the new A vanishes at ep = 0 (s, t, w); integrability at a point.
   Prints (R36): denominator factors of the new A that are not letters of the original A, and the ep = 0 couplings
   between sectors (off-diagonal blocks), for the next step. Output: assemble_ffb.m, assemble_ffb.txt *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result"; vars = {s, t, w};
dm = Get[FileNameJoin[{out, "de_matrix_ffb.m"}]]; A = dm["A"]; n = Length[dm["masters"]];
e0 = Get[FileNameJoin[{out, "eps0_ffb.m"}]]; T0 = e0["T"];
lee = Get[FileNameJoin[{out, "blocks2x2_lee_ffb.m"}]]["blocks"];
blocks = Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"];
T2 = IdentityMatrix[n]; Do[T2[[b[[1]], b[[1]]]] = b[[3]], {b, lee}];
T = Map[Together, T0 . T2, {2}];
pr["TOOL T built; entries with Sqrt: ", Count[Flatten[T], e_ /; !FreeQ[e, Power[_, 1/2 | -1/2]]]];
(* every piece acts inside one sector, so T is block-diagonal: invert and transform block by block *)
gate["T_block_diagonal", AllTrue[Flatten@Table[If[bi =!= bj, Flatten[T[[bi, bj]]], {0}], {bi, blocks}, {bj, blocks}], # === 0 &]];
Tb = AssociationMap[T[[#, #]] &, blocks]; Tib = AssociationMap[Map[Together, Inverse[Tb[#]], {2}] &, blocks];
An = Table[ConstantArray[0, {n, n}], {3}];
Do[An[[v, bi, bj]] = Map[Together, Tib[bi] . A[[v, bi, bj]] . Tb[bj] - If[bi === bj, Tib[bi] . D[Tb[bi], vars[[v]]], 0], {2}],
  {v, 3}, {bi, blocks}, {bj, blocks}];
gate["T_algebraic", FreeQ[T, Log | ArcTanh | ArcTan | ArcCoth | ArcCot | ArcSinh | ArcSin | PolyLog]];
gate["diagonal_entries_vanish_at_ep0", AllTrue[Range[3], AllTrue[Together[Diagonal[An[[#]]] /. ep -> 0], Function[e, e === 0]] &]];
pt = {s -> 3/7, t -> -5/11, w -> 2/13, ep -> 3/101};
gate["integrability", And @@ Flatten@Table[Together[(D[An[[a]], vars[[b]]] /. pt) - (D[An[[b]], vars[[a]]] /. pt) + (An[[a]] /. pt) . (An[[b]] /. pt) - (An[[b]] /. pt) . (An[[a]] /. pt)] === ConstantArray[0, {n, n}], {a, 3}, {b, a + 1, 3}]];
facs[m_] := DeleteDuplicates@Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[m]];
lettersA = Select[facs[A], !FreeQ[#, s | t | w] && FreeQ[#, ep] &];
newF = Select[facs[An], !FreeQ[#, s | t | w] && FreeQ[#, ep] &];
same[p_, q_] := Together[p - q] === 0 || Together[p + q] === 0;
nonLetters = Select[newF, Function[f, NoneTrue[lettersA, same[f, #] &]]];
pr["TOOL denominator factors of new A that are not letters: ", InputForm[nonLetters]];
f = OpenWrite[FileNameJoin[{out, "assemble_ffb.txt"}], PageWidth -> 250]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
w2["non-letter denominator factors: ", ToString[InputForm[nonLetters]]];
w2["\nep = 0 couplings between sectors (row block <- column block), factored:"];
Do[If[Max[bi] > Max[bj], Module[{c = Table[Map[Factor, Together[An[[v, bi, bj]] /. ep -> 0], {2}], {v, 3}]},
     If[!AllTrue[Flatten[c], # === 0 &], w2["\n", ToString[bi], " <- ", ToString[bj], ":"];
       Do[w2["  A_", ToString[vars[[v]]], " = ", ToString[InputForm[c[[v]]]]], {v, 3}]]]], {bi, blocks}, {bj, blocks}];
nc = Count[Flatten@Table[If[Max[bi] > Max[bj], AllTrue[Flatten[Together[An[[All, bi, bj]] /. ep -> 0]], # === 0 &], True], {bi, blocks}, {bj, blocks}], False];
pr["TOOL off-diagonal blocks with nonzero ep = 0 part: ", nc];
Close[f];
Put[<|"T" -> T, "A" -> An, "nonLetters" -> nonLetters, "gates" -> gates|>, FileNameJoin[{out, "assemble_ffb.m"}]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE assemble"];
