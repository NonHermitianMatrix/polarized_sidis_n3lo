(* x449b_acc (2026-12-19, notes 245(i)) = x449 for the files given as arguments.  x449_f15acc: F15 gluon omega has accuracy -1 at eps^0 (x448), the quark omega of the same transport does
   not.  omega = (K . Dm) . ht: per order of ht its lowest accuracy (gch file and quark v240 file), per key of both files P and the accuracy
   of the eps^-1, eps^0 terms. *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/Kfam/";
acc[x_] := If[x === 0 || ExactNumberQ[x], Infinity, Accuracy[x]];
Do[With[{r = Get[odir <> f]["res"][1/3]},
   Print[f, ": ht lowest accuracy per order ", N[Min[acc /@ Flatten[{#}]] & /@ Transpose[r["ht"]], 4]];
   Print["   f lowest accuracy per order ", N[Min[acc /@ Flatten[{#}]] & /@ Transpose[r["f"]], 4]];
   Print["   P per key ", Tally[Values[r["omega"]][[All, "P"]]]];
   Print["   accuracy at eps^-1, eps^0 (worst 4 keys) ", InputForm[MinimalBy[KeyValueMap[{#1, #2["P"], N[acc[Lookup[Association[Rule @@@ #2["ser"]], -1, 0]], 4], N[acc[Lookup[Association[Rule @@@ #2["ser"]], 0, 0]], 4]} &, r["omega"]], Last, 4]]]],
  {f, Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]}];
Print["done"];
