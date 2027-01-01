(* born_linear_gluon.wls: Born functions, linearly polarized gluon. *)
(* born_linear_gluon (2026-12-23, notes 245(i), class 4) = born_full_colour for the linear-gluon blocks: usage born_linear_gluon.wls <set>, set = LI (channel gq,
   raw0_gq_LI) | LO (channel qg, raw0_qg_LO).  c_vv = Res_{s23=0} of the tree forward function with both polarization vectors of the
   gluon -> v = q + ca n (ca substituted before the residue); then the block, exact in eps, with the UU residue of born_fc.m:
     LI:  c = (1-eps)/(1-2 eps) [2 (1-eps) c_vv/(-v^2) - c_UU],   LO:  c = [2 (1-eps) c_vv/(-v^2) - c_UU]/(1-2 eps),
   -v^2 = -(s t + s23)/(1+s+t-s23) at s23 = 0.  Output born_fc_<set>.m = <|ch -> <|lab -> c|>|> (plain channel name, as born_fc.m). *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; setN = args[[1]];
ch = If[setN === "LI", "gq", "qg"];
spinR = If[setN === "LI", {ca -> -(Q2 + s)/(Q2 + s - s23 + t)}, {ca -> (Q2 + t)/(Q2 + s - s23 + t)}];
fs = FileNames["d*.m", odir <> "raw0_" <> ch <> "_" <> setN];
k0 = Association[Table[lab -> Together[Total[Function[f, With[{r = Get[f]}, r["tree"] Total[#[[2]] & /@ Lookup[r["num"], lab, {}]]]] /@ fs] /. spinR], {lab, {"G", "PP"}}]];
Print[ch, " ", setN, ": ", Length[fs], " diagrams; pole orders at s23 = 0: ", Map[Exponent[Denominator[#], s23] &, k0]];
cvv = Map[Factor[Together[(Limit[s23 #, s23 -> 0] /. {Q2 -> 1, D -> 4 - 2 eps})]] &, k0];
cuu = Get[odir <> "born_fc.m"][ch]; mv2 = -s t/(1 + s + t);
res = <|ch -> Association[Table[lab -> Factor[Together[If[setN === "LI", (1 - eps)/(1 - 2 eps), 1/(1 - 2 eps)] (2 (1 - eps) cvv[lab]/mv2 - cuu[lab])]], {lab, {"G", "PP"}}]]|>;
Put[res, odir <> "born_fc_" <> setN <> ".m"];
Do[Print[lab, ": c_vv = ", InputForm[cvv[lab]], "\n   c_UU = ", InputForm[cuu[lab]], "\n   block = ", InputForm[res[ch][lab]],
   "\n   block/UU at eps = 0: ", InputForm[Factor[Together[(res[ch][lab]/cuu[lab]) /. eps -> 0]]]], {lab, {"G", "PP"}}];
