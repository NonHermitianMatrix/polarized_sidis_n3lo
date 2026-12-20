(* x458_odiff (2026-12-19, notes 245(i)): actual change of omega between two files (old HJ from hjNum vs new HJ from hjSer): per order
   eps^-3..eps^0 the largest |new - old| over keys (absolute, and relative to max(1,|value|)), with its key and value.  Significance-arithmetic
   tags are pessimistic over long chains (quark pole check: residual 3e-18 where the tags claim 6 digits), so the real sensitivity is read
   from the difference.  usage: compare_two_transport_results.wls <old> <new> ... (pairs of files in Kfam/) *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/Kfam/"; args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
Do[With[{o = Get[odir <> args[[2 i - 1]]]["res"][1/3]["omega"], n = Get[odir <> args[[2 i]]]["res"][1/3]["omega"]},
   Print[args[[2 i - 1]], " -> ", args[[2 i]], ": keys ", Length[n]];
   Do[With[{t = Table[With[{a = Lookup[Association[Rule @@@ o[k]["ser"]], j, 0], b = Lookup[Association[Rule @@@ n[k]["ser"]], j, 0]},
         {k, N[Abs[SetPrecision[b, 60] - SetPrecision[a, 60]], 4], N[Abs[SetPrecision[b, 60] - SetPrecision[a, 60]]/Max[1, Abs[SetPrecision[b, 60]]], 4], N[SetPrecision[b, 60], 12]}], {k, Keys[n]}]},
      Print["   eps^", j, ": max |diff| ", ScientificForm[Max[t[[All, 2]]], 3], " max rel ", ScientificForm[Max[t[[All, 3]]], 3], " at ", InputForm[First[MaximalBy[t, #[[3]] &]][[{1, 4}]]]]], {j, -3, 0}]],
  {i, Length[args]/2}];
Print["done"];
