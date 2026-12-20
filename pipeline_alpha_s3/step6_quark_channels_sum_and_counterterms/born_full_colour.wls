(* x214_born (2026-12-14, notes item 242(e)): full-colour Born forward functions of the channels qq, qg, gq in the normalization of
   the one-loop and two-loop raw integrands (same generator e52_gen0, same raw script x83b_raw0): the tree forward function is
   K0 = sum_d tree_d num_d, a pole c/s23 at the one-particle cut; c(s, t, eps) = Res_{s23=0} K0 per channel and projection
   (Q2 = 1, D = 4 - 2 eps).  The Born omega_1 is proportional to c delta(s23) with the convention of K1 (fixed by the eps^-1 pole
   of omega_2 at s23 > 0).  Comparison with the leading-colour born.m (m20, no colour): the ratio must be a constant.
   output nnlo/born_fc.m = <|ch -> <|lab -> c|>|> *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
res = Association[Table[ch -> Module[{fs = FileNames["d*.m", odir <> "raw0_" <> ch <> "_UU"], k0},
      k0 = Association[Table[lab -> Together[Total[Function[f, With[{r = Get[f]},
              r["tree"] Total[#[[2]] & /@ Lookup[r["num"], lab, {}]]]] /@ fs]], {lab, {"G", "PP"}}]];
      Print[ch, ": ", Length[fs], " diagrams; pole orders at s23 = 0: ", Map[Exponent[Denominator[#], s23] &, k0]];
      Map[Factor[Together[(Limit[s23 #, s23 -> 0] /. {Q2 -> 1, D -> 4 - 2 eps})]] &, k0]], {ch, {"qq", "qg", "gq"}}]];
Put[res, odir <> "born_fc.m"];
Do[Print[ch, " ", lab, ": ", InputForm[res[ch][lab]]], {ch, Keys[res]}, {lab, {"G", "PP"}}];
lcb = Get[odir <> "born.m"] /. Q2 -> 1;
Print["ratio to born.m at leading N (qq): ", Table[lab -> Factor[Together[Limit[res["qq"][lab]/SUNN, SUNN -> Infinity]/lcb[lab]]], {lab, {"G", "PP"}}]];
