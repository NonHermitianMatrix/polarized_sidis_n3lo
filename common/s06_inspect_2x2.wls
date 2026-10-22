(* s06 step 2i: the five two-master sectors of rr129 after the eps^0 removal of s06_eps0_removal.wls (untouched there).
   Prints their eps = 0 matrices in s, t, w (factored), the eigenvalues of A0_s, and Mathematica's DSolve of the
   eps = 0 system along s (t, w as parameters). Output: s06_result/inspect_2x2_ffb.txt *)
$HistoryLength = 0;
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
e0 = Get[FileNameJoin[{out, "eps0_ffb.m"}]]; An = e0["A"]; vars = {s, t, w};
blocks = Select[Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"], Length[#] == 2 &];
f = OpenWrite[FileNameJoin[{out, "inspect_2x2_ffb.txt"}], PageWidth -> 250]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
Do[Module[{a0 = Table[Map[Factor, Together[An[[v, ii, ii]] /. ep -> 0], {2}], {v, 3}], sol},
    w2["\n==== block ", ToString[ii], " ===="];
    Do[w2["A0_", ToString[vars[[v]]], " = ", ToString[InputForm[a0[[v]]]]], {v, 3}];
    w2["eigenvalues of A0_s: ", ToString[InputForm[Factor /@ Eigenvalues[a0[[1]]]]]];
    w2["trace 1-form potential: ", ToString[InputForm[Simplify[Integrate[Tr[a0[[1]]], s]]]]];
    sol = TimeConstrained[Quiet[DSolve[{f1'[s] == a0[[1, 1, 1]] f1[s] + a0[[1, 1, 2]] f2[s], f2'[s] == a0[[1, 2, 1]] f1[s] + a0[[1, 2, 2]] f2[s]}, {f1, f2}, s]], 600, $Aborted];
    w2["DSolve along s: ", ToString[InputForm[Simplify[{f1[s], f2[s]} /. sol]]]]], {ii, blocks}];
Close[f];
