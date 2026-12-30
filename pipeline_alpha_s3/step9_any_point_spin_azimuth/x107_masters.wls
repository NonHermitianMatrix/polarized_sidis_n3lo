(* x107_masters: the masters of the eps-form subsystem of each family, one line "fam i a1,..,a9" (input of x107_regions.py) *)
odir = "/path/to/workdir/detector_test/nnlo/";
fams = ReadList[odir <> "allch_e/" <> Last[$CommandLine], String];
str = OpenWrite[odir <> "allch_e/masters_S.txt"];
Do[Quiet[Check[Module[{e = Get[odir <> "Kfam/" <> f <> "_sl_eformv.m"], ms},
     ms = Get[odir <> "Kfam/" <> f <> "_sl_b0.m"]["Masters"][[e["S"]]];
     Do[WriteString[str, f, " ", i, " ", StringRiffle[ToString /@ (List @@ ms[[i]]), ","], "\n"], {i, Length[ms]}]], Print["skip ", f]]], {f, fams}];
Close[str]; Print["done"];
