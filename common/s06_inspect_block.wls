(* s06 diagnostic (R36): the eps = 0 equations of one sector of family FAMILY, from eps0.m (after the eps^0 removal).
   BLOCK = master indices separated by underscores, e.g. 1_2 (qsub -v splits values at commas). Prints A0_s, A0_t, A0_w (factored), the eigenvalues of each, the residue
   eigenvalues of A0_s at its poles, and Mathematica's DSolve of the eps = 0 system along s (t, w parameters).
   Output: s06_result/fam/<family>/inspect_block_<i>.txt *)
$HistoryLength = 0;
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
e0 = Get[FileNameJoin[{out, "eps0.m"}]]; An = e0["A"]; vars = {s, t, w};
ii = ToExpression /@ StringSplit[Environment["BLOCK"], "_"]; nb = Length[ii];
a0 = Table[Map[Factor, Together[An[[v, ii, ii]] /. ep -> 0], {2}], {v, 3}];
f = OpenWrite[FileNameJoin[{out, "inspect_block_" <> ToString[First[ii]] <> ".txt"}], PageWidth -> 250];
w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
w2["family ", famName, ", block ", ToString[ii], ", masters ", ToString[InputForm[Get[FileNameJoin[{out, "de_matrix.m"}]]["masters"][[ii]]]]];
Do[w2["A0_", ToString[vars[[v]]], " = ", ToString[InputForm[a0[[v]]]]];
   w2["  eigenvalues: ", ToString[InputForm[Factor /@ Eigenvalues[a0[[v]]]]]], {v, 3}];
poles = DeleteDuplicates[s /. Solve[# == 0, s][[1]] & /@ Select[DeleteDuplicates@Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[a0[[1]]]], Exponent[#, s] === 1 &]];
Do[w2["  residue of A0_s at s = ", ToString[InputForm[x0]], ": eigenvalues ", ToString[InputForm[Factor /@ Eigenvalues[Together[SeriesCoefficient[(s - x0) a0[[1]], {s, x0, 0}]]]]]], {x0, poles}];
fs = Table[Unique["f"], {nb}];
sol = TimeConstrained[Quiet[DSolve[Thread[(Derivative[1][#][s] & /@ fs) == a0[[1]] . (#[s] & /@ fs)], fs, s]], 600, $Aborted];
w2["DSolve along s: ", ToString[InputForm[Simplify[(#[s] & /@ fs) /. sol]]]];
Close[f]; WriteString["stdout", "DONE inspect block\n"];
