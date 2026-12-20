(* x205_depth (2026-12-14, notes item 240): order K that step 4 must reach so that omega is exact through eps^0 at y_e (item 238(c)):
   K = pT + pK, pT = eps pole order of diag(1/c_b0) T(y_e), pK = largest eps pole order of the amplitude coefficients at y_e (balance: none
   assumed; if the driver balances, the transport reports a lower exact order and x203 raises K).  Prints "K = <n>".
   usage: needed_eps_order_per_family.wls <fam> <suf> [ye = 1/3] *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; suf = args[[2]];
ye = If[Length[args] >= 3, ToExpression[args[[3]]], 1/3];
g = Get[odir <> "Kfam/" <> fam <> suf <> "_gframe.m"]; b0 = Get[odir <> "Kfam/" <> fam <> suf <> "_b0.m"]; dsc = Get[odir <> "Kfam/" <> fam <> suf <> "_disc.m"];
kfa = Get[odir <> "Kfam/" <> fam <> "_sl.m"]; S = g["S"]; idxS = dsc["Idx"][[S]];
lowE[x_] := If[x === 0, Infinity, Exponent[Normal[Series[x, {eps, 0, 0}]] + eps^99, eps, Min]];
pT = Max[0, -Min[lowE /@ Flatten[Together[DiagonalMatrix[1/b0["c"][[S]]] . (g["T"] /. s23 -> ye)]]]];
pK = Max[0, Max[Table[-Min[lowE /@ Together[kv[[idxS]] /. s23 -> ye]], {kv, Values[kfa["K"]]}]]];
Print["pT = ", pT, ", pK = ", pK]; Print["K = ", Max[3, pT + pK]];
