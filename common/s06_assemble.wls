(* s06 step 2l: combine the transformations found so far for rr129 (d-factorizing basis) into one 29x29 T and apply it:
   T = T_eps0 (s06_eps0_removal.wls: 15 triangular sectors) . T_2x2 (s06_2x2_lee.wls: five two-master sectors, embedded).
   Gates: every diagonal block of the new A vanishes at ep = 0 (s, t, w); integrability at a point.
   Prints (R36): denominator factors of the new A that are not letters of the original A, and the ep = 0 couplings
   between sectors (off-diagonal blocks), for the next step. Output: assemble_ffb.m, assemble_ffb.txt *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];   (* famName, out, ... *)
tStart = AbsoluteTime[]; tm[label_] := pr["TIME ", label, " ", Round[AbsoluteTime[] - tStart, 0.1], " s"];   (* phase timings *)
e0 = Get[FileNameJoin[{out, "eps0.m"}]]; T0 = e0["T"]; vars = e0["vars"]; A = e0["Ain"]; n = Length[A[[1]]];   (* DE in eps0's variables *)
lee = Get[FileNameJoin[{out, "lee.m"}]]["blocks"];
blocks = e0["blocks"];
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
(* sectors Lee could not reduce (lee.m "failed") keep their eps^0 block for CANONICA's diagonal step (s06_offdiag2.wls);
   every other diagonal entry must vanish at ep = 0 *)
canIdx = Flatten[Get[FileNameJoin[{out, "lee.m"}]]["failed"]];
badDiag = Select[Complement[Range[n], canIdx], Function[i, AnyTrue[Range[3], Together[An[[#, i, i]] /. ep -> 0] =!= 0 &]]];
pr["TOOL masters of sectors left to CANONICA: ", Length[canIdx], "; other diagonal entries nonzero at ep = 0: ", badDiag];
gate["diagonal_entries_vanish_at_ep0", badDiag === {}];
pt = Append[Thread[vars -> {3/7, -5/11, 2/13}], ep -> 3/101];
dAt[m_, x_, pt_] := D[m /. DeleteCases[pt, x -> _], x] /. pt;   (* derivative at the point: other variables fixed first *)
gate["integrability", And @@ Flatten@Table[Together[dAt[An[[a]], vars[[b]], pt] - dAt[An[[b]], vars[[a]], pt] + (An[[a]] /. pt) . (An[[b]] /. pt) - (An[[b]] /. pt) . (An[[a]] /. pt)] === ConstantArray[0, {n, n}], {a, 3}, {b, a + 1, 3}]];
facs[m_] := DeleteDuplicates@Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[m]];
lettersA = Select[facs[A], !FreeQ[#, Alternatives @@ vars] && FreeQ[#, ep] &];
newF = Select[facs[An], !FreeQ[#, Alternatives @@ vars] && FreeQ[#, ep] &];
same[p_, q_] := Together[p - q] === 0 || Together[p + q] === 0;
nonLetters = Select[newF, Function[f, NoneTrue[lettersA, same[f, #] &]]];
pr["TOOL denominator factors of new A that are not letters: ", InputForm[nonLetters]];
f = OpenWrite[FileNameJoin[{out, "assemble.txt"}], PageWidth -> 250]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
w2["non-letter denominator factors: ", ToString[InputForm[nonLetters]]];
w2["\nep = 0 couplings between sectors (row block <- column block), factored:"];
Do[If[Max[bi] > Max[bj], Module[{c = Table[Map[Factor, Together[An[[v, bi, bj]] /. ep -> 0], {2}], {v, 3}]},
     If[!AllTrue[Flatten[c], # === 0 &], w2["\n", ToString[bi], " <- ", ToString[bj], ":"];
       Do[w2["  A_", ToString[vars[[v]]], " = ", ToString[InputForm[c[[v]]]]], {v, 3}]]]], {bi, blocks}, {bj, blocks}];
nc = Count[Flatten@Table[If[Max[bi] > Max[bj], AllTrue[Flatten[Together[An[[All, bi, bj]] /. ep -> 0]], # === 0 &], True], {bi, blocks}, {bj, blocks}], False];
pr["TOOL off-diagonal blocks with nonzero ep = 0 part: ", nc];
Close[f];
Put[<|"T" -> T, "A" -> An, "nonLetters" -> nonLetters, "gates" -> gates|>, FileNameJoin[{out, "assemble.m"}]];
tm["total"]; pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE assemble"];
