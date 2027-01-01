(* write_function_values.wls: writes function_values.txt *)
(* write_function_values.wls (2026-12-31): hats of the nodes of the F_L line as numbers (N = 3), one line per channel, structure function and monomial Nf^a cm1^b cm2^c -> cl3/nodes.txt *)
odir = "/path/to/workdir/detector_test/nnlo/"; fs = Join[FileNames["hat518_61o20_*.hz100.m", odir], FileNames["hatqo_61o20_*.hz100.m", odir], {odir <> "hat518_61o20_m13o25_3o10.hz100c.m", odir <> "hatqo_61o20_m13o25_3o10.m"}]; $MaxExtraPrecision = 1000;
L = Flatten[Table[Module[{a = Get[f], p}, p = a["point"]; If[p[[2]] =!= p[[3]] - 41/50, {},
   Print[p, " residuals ", ScientificForm[Max[Values[a["poleResidual"]]], 3], "  no masters: ", a["noMasters"]];
   Table[With[{e = Expand[a["hats"][ch][r] /. SUNN -> 3]}, StringRiffle[{ToString[InputForm[p[[3]]]], ch, r, StringRiffle[ToString /@ #[[1]], ","], ToString[CForm[N[#[[2]], 25]]]}, " "] & /@ CoefficientRules[e, {Nf, cm1, cm2}]], {ch, Keys[a["hats"]]}, {r, {"F1", "F2"}}]]], {f, fs}]];
Export[odir <> "cl3/nodes.txt", StringRiffle[L, "\n"], "Text"]; Print["lines ", Length[L]];
