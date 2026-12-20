(* x459_hats (2026-12-20, notes 245(i)): the final O(alphaS^3) hats of all channels in clean form.  Reads Kfam/hat_fc_as3_point_sum206_v10_lc.m
   (quark channels) and hat_gluon_as3_point.m (qg, gq, gg); per channel and F1, F2: polynomial coefficients of D(N) F in {SUNN, Nf, cm1, cm2}
   with D = SUNN^3 (SUNN^2 - 1), and the value at SUNN = 3 as coefficients in {Nf, cm1, cm2}; 12 digits (measured error about 1e-11 relative,
   notes 245(i); the significance tags are not used).  Writes hats_as3_all_clean.m. *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
hq = Get[odir <> "hat_fc_as3_point_sum206_v10_lc.m"]["hats"]; hg = Get[odir <> "hat_gluon_as3_point.m"]["hats"];
all = Join[hq, hg]; Print["channels ", Keys[all]];
cl[x_] := Chop[N[SetPrecision[x, 60], 12], 10^-11];
out = Association[Table[ch -> Association[Table[r -> Module[{e = all[ch][r], num, at3, im},
        num = Expand[Together[SetPrecision[e, 60] SUNN^3 (SUNN^2 - 1)]];
        im = Max[Abs[Im[Flatten[CoefficientList[num, {SUNN, Nf, cm1, cm2}]]]]];
        at3 = Expand[SetPrecision[e, 60] /. SUNN -> 3];
        Print[ch, " ", r, ": max |Im| of coefficients ", N[im, 3]];
        Print["   SUNN^3 (SUNN^2-1) ", r, " = ", InputForm[cl[Re[#[[2]]]] Times @@ ({SUNN, Nf, cm1, cm2}^#[[1]]) & /@ CoefficientRules[num, {SUNN, Nf, cm1, cm2}]]];
        Print["   at SUNN = 3: ", InputForm[cl[Re[#[[2]]]] Times @@ ({Nf, cm1, cm2}^#[[1]]) & /@ CoefficientRules[at3, {Nf, cm1, cm2}]]];
        <|"DtimesF" -> Total[cl[Re[#[[2]]]] Times @@ ({SUNN, Nf, cm1, cm2}^#[[1]]) & /@ CoefficientRules[num, {SUNN, Nf, cm1, cm2}]],
          "atN3" -> Total[cl[Re[#[[2]]]] Times @@ ({Nf, cm1, cm2}^#[[1]]) & /@ CoefficientRules[at3, {Nf, cm1, cm2}]]|>], {r, {"F1", "F2"}}]], {ch, Keys[all]}]];
Put[<|"point" -> {3, -1/2, 1/3}, "units" -> "alphaS^3 eq^2, Q = mu = 1, full function at s23 > 0", "D" -> SUNN^3 (SUNN^2 - 1), "hats" -> out|>, odir <> "hats_as3_all_clean.m"];
Print["done"];
