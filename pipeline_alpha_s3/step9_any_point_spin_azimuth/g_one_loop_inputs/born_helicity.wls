(* born_helicity.wls: Born functions, longitudinal polarization. *)
(* born_helicity (2026-12-23, notes 245(i), class 3) = born_linear_gluon for the helicity blocks HH: channels qq, gq, qg (raw0_<ch>_HH of born_integrand_helicity).
   c_raw = Res_{s23=0} of the tree forward function with the raw helicity insertion (ca, cb substituted before the residue); block, exact
   in eps, as y31_K1 (sign sigma = 1), -v^2 = -s t/(1+s+t) at s23 = 0:
     qq: c = [c_raw/(-v^2) - c_UU]/(1-2 eps),  gq: c = (1-eps) c_raw/((1-2 eps)(-v^2)),  qg: c = c_raw/((1-2 eps)(-v^2)).
   Output born_fc_HH.m = <|ch -> <|lab -> c|>|>.  Printed: block/UU at eps = 0 (qq: helicity conservation on the quark line gives +1 or -1). *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/";
spinR = {ca -> -(Q2 + s)/(Q2 + s - s23 + t), cb -> (Q2 + t)/(Q2 + s - s23 + t)};
cuuA = Get[odir <> "born_fc.m"]; mv2 = -s t/(1 + s + t);
res = Association[Table[Module[{fs, k0, craw, cuu, blk},
     fs = FileNames["d*.m", odir <> "raw0_" <> ch <> "_HH"];
     k0 = Association[Table[lab -> Together[Total[Function[f, With[{r = Get[f]}, r["tree"] Total[#[[2]] & /@ Lookup[r["num"], lab, {}]]]] /@ fs] /. spinR], {lab, {"G", "PP"}}]];
     Print[ch, " HH: ", Length[fs], " diagrams; pole orders at s23 = 0: ", Map[Exponent[Denominator[#], s23] &, k0]];
     craw = Map[Factor[Together[(Limit[s23 #, s23 -> 0] /. {Q2 -> 1, D -> 4 - 2 eps})]] &, k0];
     cuu = cuuA[ch];
     blk = Association[Table[lab -> Factor[Together[Switch[ch, "qq", (craw[lab]/mv2 - cuu[lab])/(1 - 2 eps), "gq", (1 - eps) craw[lab]/((1 - 2 eps) mv2), "qg", craw[lab]/((1 - 2 eps) mv2)]]], {lab, {"G", "PP"}}]];
     Do[Print[ch, " ", lab, ": c_raw = ", InputForm[craw[lab]], "\n   c_UU = ", InputForm[cuu[lab]], "\n   block = ", InputForm[blk[lab]],
       "\n   block/UU at eps = 0: ", InputForm[Factor[Together[(blk[lab]/cuu[lab]) /. eps -> 0]]]], {lab, {"G", "PP"}}];
     ch -> blk], {ch, {"qq", "gq", "qg"}}]];
Put[res, odir <> "born_fc_HH.m"];
