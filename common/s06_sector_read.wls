(* s06 diagnostic (R36): the actual maximal-cut DE of a few sectors (SECTORS = ids separated by ':'): per sector the
   masters, the ep powers present in A (Laurent range of every entry), A at ep^0 (factored; triangular or not), the
   ep^1 coefficient, and whether A is linear in ep (A = A0 + ep A1). Output: s06_result/sec/read_<first id>.txt *)
$HistoryLength = 0;
R = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result/sec";
ids = StringSplit[Environment["SECTORS"], ":"]; ep = Symbol["ep"];
f = OpenWrite[FileNameJoin[{R, "read_" <> First[ids] <> ".txt"}], PageWidth -> 400]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
Do[Module[{dm = Get[FileNameJoin[{R, id, "de_matrix.m"}]], A, vs, n, lo, hi, A0, A1, lin},
    A = Map[Together, dm["A"], {3}]; vs = dm["vars"]; n = Length[dm["masters"]];
    lo = Min[Table[If[A[[v, i, k]] === 0, Infinity, Exponent[Numerator[A[[v, i, k]]], ep, Min] - Exponent[Denominator[A[[v, i, k]]], ep, Min]], {v, 3}, {i, n}, {k, n}]];
    hi = Max[Table[If[A[[v, i, k]] === 0, -Infinity, Exponent[Numerator[A[[v, i, k]]], ep] - Exponent[Denominator[A[[v, i, k]]], ep]], {v, 3}, {i, n}, {k, n}]];
    lin = AllTrue[Flatten[A], PolynomialQ[Together[#] Denominator[Together[#]] /. ep -> ep, ep] &];
    w2["\n==== ", id, ": ", n, " masters ", ToString[InputForm[dm["masters"]]]];
    w2["ep powers: lowest ", lo, ", highest (num - den degree) ", hi, "; denominators free of ep: ",
      AllTrue[Flatten[A], FreeQ[Denominator[#], ep] &]];
    If[lo >= 0,
      A0 = Map[Factor, A /. ep -> 0, {3}]; A1 = Map[Factor, Together[(A - (A /. ep -> 0))/ep] /. ep -> 0, {3}];
      w2["A0 nonzero pattern (v=s,t,w): ", ToString[Table[Map[If[# === 0, 0, 1] &, A0[[v]], {2}], {v, 3}]]];
      w2["A0 lower triangular: ", AllTrue[Range[3], Function[v, AllTrue[Flatten[Table[If[k > i, A0[[v, i, k]], 0], {i, n}, {k, n}]], # === 0 &]]],
        "; upper triangular: ", AllTrue[Range[3], Function[v, AllTrue[Flatten[Table[If[k < i, A0[[v, i, k]], 0], {i, n}, {k, n}]], # === 0 &]]]];
      w2["A linear in ep (A = A0 + ep A1 exactly): ", AllTrue[Flatten[Together[A - (A /. ep -> 0) - ep A1]], # === 0 &]];
      w2["A0_s = ", ToString[InputForm[A0[[1]]]]];
      w2["A0_t = ", ToString[InputForm[A0[[2]]]]];
      w2["A0_w = ", ToString[InputForm[A0[[3]]]]],
      w2["A has ep poles; A at leading order ep^", lo, " (s): ", ToString[InputForm[Map[Factor, SeriesCoefficient[#, {ep, 0, lo}] & /@ A[[1]], {2}]]]]]],
  {id, ids}];
Close[f]; WriteString["stdout", "DONE read\n"];
