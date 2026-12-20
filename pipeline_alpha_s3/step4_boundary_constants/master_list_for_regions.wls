(* x111_masters_g (2026-12-08, notes item 185): all masters of the discontinuity subsystem (b0 order = S of x120_gframe) for the families
   on the command line, one line "fam i a1,..,a9", output allch_e/masters_g.txt (appended) -- census input for x110g (option gen). *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
fams = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
str = OpenAppend[odir <> "allch_e/masters_g.txt"];
Do[Quiet[Check[Module[{ms = Get[odir <> "Kfam/" <> f <> "_sl_b0.m"]["Masters"]},
     Do[WriteString[str, f, " ", i, " ", StringRiffle[ToString /@ (List @@ ms[[i]]), ","], "\n"], {i, Length[ms]}]], Print["skip ", f]]], {f, fams}];
Close[str]; Print["done"];
