(* x196_slnb (2026-12-14, notes item 236): the discontinuity subsystem in the numerator basis of x195 as suffix _slnb, so that the
   step-3 chain (x98_b0, block eps-forms, frame) runs on it unchanged:  Kfam/<fam>_slnb_disc.m = <|Idx, Masters (replaced masters by
   their numerator integrals), B -> B' of x195, Pop|>,  Kfam/<fam>_slnb_blocks.m = Kfam/<fam>_sl_blocks.m (same sectors, same blocks).
   usage: discontinuity_system_in_numerator_basis.wls <fam> *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]];
dd = Get[odir <> "Kfam/" <> fam <> "_sl_disc.m"]; nb = Get[odir <> "Kfam/" <> fam <> "_sl_nb.m"];
ms = dd["Masters"]; hd = Head[First[ms]];
rep = (hd @@ #[[1]] -> hd @@ #[[2]]) & /@ nb["choice"];
Put[<|"Idx" -> dd["Idx"], "Masters" -> (ms /. rep), "B" -> nb["B"], "Pop" -> dd["Pop"]|>, odir <> "Kfam/" <> fam <> "_slnb_disc.m"];
CopyFile[odir <> "Kfam/" <> fam <> "_sl_blocks.m", odir <> "Kfam/" <> fam <> "_slnb_blocks.m", OverwriteTarget -> True];
Print[fam, ": replaced ", InputForm[rep], "; near factors left ", Length[nb["near"]], ", mixed ", Length[nb["mixed"]]];
