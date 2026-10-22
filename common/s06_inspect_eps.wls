(* s06 step 2m (diagnostic, R36): the epsilon dependence left in S = A/ep after the integer eps rescaling of
   s06_eps_normalize.wls (FactorDependence found no constant transformation). For every nonzero entry: is it
   g(ep) h(s,t,w)? (test: d/dep d/dx log(entry) = 0 for x = s, t, w); print g(ep) up to a constant, or the entry.
   Output: s06_result/inspect_eps_ffb.txt *)
$HistoryLength = 0;
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result"; vars = {s, t, w};
r = Get[FileNameJoin[{out, "eps_normalize_ffb.m"}]]; S = r["S"]; k = r["k"]; n = Length[S[[1]]];
blocks = Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"];
blk[i_] := First@Select[blocks, MemberQ[#, i] &];
f = OpenWrite[FileNameJoin[{out, "inspect_eps_ffb.txt"}], PageWidth -> 250]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
w2["k_i by master: ", ToString[Transpose[{Range[n], k}]]];
fact[e_] := AllTrue[vars, Together[D[D[Log[e], ep], #]] === 0 &];
gpart[e_] := Factor[Together[e/(e /. ep -> 1)]];
cls = <|"indep" -> 0, "factor" -> 0, "mixed" -> 0|>; gs = {};
Do[With[{e = S[[v, i, j]]}, If[e =!= 0,
    Which[FreeQ[e, ep], cls["indep"]++,
      fact[e], cls["factor"]++; AppendTo[gs, {i, j, gpart[e]}],
      True, cls["mixed"]++; w2["MIXED [", ToString[i], ",", ToString[j], "] (", ToString[vars[[v]]], ", blocks ", ToString[blk[i]], "<-", ToString[blk[j]], "): ", ToString[InputForm[Factor[e]]]]]]],
  {v, 3}, {i, n}, {j, n}];
w2["\ncounts: ", ToString[cls]];
w2["\nfactorizable entries: distinct g(ep) per (i,j):"];
Do[w2["[", ToString[g[[1]]], ",", ToString[g[[2]]], "] g = ", ToString[InputForm[g[[3]]]]], {g, DeleteDuplicates[gs]}];
Close[f];
WriteString["stdout", "counts: ", cls, "\n"];
