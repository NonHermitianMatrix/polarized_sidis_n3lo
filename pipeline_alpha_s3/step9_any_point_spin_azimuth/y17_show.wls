(* y17_show (2026-12-23): prints the result of an assembled point (hat518 file of x518e_assemble): pole residuals and F-hat_1, F-hat_2
   of every channel at N = 3 as polynomials in Nf, cm1, cm2.  usage: y17_show.wls <hat file in nnlo/> [digits = 20] *)
odir = "/path/to/workdir/detector_test/nnlo/"; args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
h = Get[odir <> args[[1]]]; dg = If[Length[args] >= 2, ToExpression[args[[2]]], 20];
Print["point (s, t, s23) = ", InputForm[h["point"]], "; units: ", h["units"], "; boundary tag: ", h["boundaryTag"], "; counterterm included: ", h["withCT"]];
Print["largest relative pole residual per {channel, projection}: ", InputForm[N[h["poleResidual"], 3]]];
Do[Print[ch, " ", r, " (N = 3) = ", InputForm[N[Expand[Together[h["hats"][ch][r] /. SUNN -> 3]], dg]]], {ch, Keys[h["hats"]]}, {r, {"F1", "F2"}}];
