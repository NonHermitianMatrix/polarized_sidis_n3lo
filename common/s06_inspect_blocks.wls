(* s06 step 2g: print the actual DE matrices of the two diagonal blocks of rr129 (d-factorizing basis, Q2 = 1) that are
   not in epsilon form, so that the tool can be chosen from their structure. Output: s06_result/inspect_blocks_ffb.txt *)
$HistoryLength = 0;
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
dm = Get[FileNameJoin[{out, "de_matrix_ffb.m"}]]; A = dm["A"]; ms = dm["masters"]; vars = dm["vars"];
blk = {{7, 8, 9, 10, 11}, {28, 29}};
f = OpenWrite[FileNameJoin[{out, "inspect_blocks_ffb.txt"}], PageWidth -> 250];
w2[x__] := WriteString[f, x, "\n"];
w2["masters (index -> integral):"]; Do[w2[ToString[i], " -> ", ToString[InputForm[ms[[i]]]]], {i, Length[ms]}];
Do[
  w2["\n==== block ", ToString[ii], " ===="];
  Do[w2["\n-- A_", ToString[v], " diagonal block, factored entries --"];
    Do[w2["[", ToString[ii[[i]]], ",", ToString[ii[[k]]], "] = ", ToString[InputForm[Factor[A[[Position[vars, v][[1, 1]], ii[[i]], ii[[k]]]]]]]],
      {i, Length[ii]}, {k, Length[ii]}], {v, vars}];
  w2["\n-- A_s block at ep = 0, factored --"];
  Do[w2["[", ToString[ii[[i]]], ",", ToString[ii[[k]]], "] = ", ToString[InputForm[Factor[A[[1, ii[[i]], ii[[k]]]] /. ep -> 0]]]], {i, Length[ii]}, {k, Length[ii]}];
  w2["\n-- couplings to lower masters (A_s rows of the block, nonzero columns outside it) --"];
  Do[w2["row ", ToString[r], ": columns ", ToString[Select[Complement[Range[Length[ms]], ii], A[[1, r, #]] =!= 0 &]]], {r, ii}],
  {ii, blk}];
Close[f];
