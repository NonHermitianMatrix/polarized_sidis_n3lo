(* born_transversity.wls: Born functions, transversity. *)
(* born_transversity (2026-12-23, notes 245(i)) = born_full_colour for the transversity block (raw0_qq_XX, spin constants substituted before the
   residue), output born_fc_xx.m; comparison with the leading-colour bornXX.m of m61.  Original header follows. *)
(* born_full_colour (2026-12-14, notes item 242(e)): full-colour Born forward functions of the channels qq, qg, gq in the normalization of
   the one-loop and two-loop raw integrands (same generator e52_gen0, same raw script x83b_raw0): the tree forward function is
   K0 = sum_d tree_d num_d, a pole c/s23 at the one-particle cut; c(s, t, eps) = Res_{s23=0} K0 per channel and projection
   (Q2 = 1, D = 4 - 2 eps).  The Born omega_1 is proportional to c delta(s23) with the convention of K1 (fixed by the eps^-1 pole
   of omega_2 at s23 > 0).  Comparison with the leading-colour born.m (m20, no colour): the ratio must be a constant.
   output nnlo/born_fc.m = <|ch -> <|lab -> c|>|> *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/";
bq = (Q2 + s - s23 + t)/(Q2 + s); aq = (-(Q2 + t)/2 + bq Q2)/((Q2 + s)/2);
QE = (Q2^2 + Q2 s - 2 Q2 s23 + Q2 t - s t)/(2 (Q2 + s)); kT2 = (QE^2 - (Q2 + t)^2/4)/Q2;
alU = Together[(-(Q2 + t)/(2 QE))/kT2]; beU = 1/QE;
spinR = {ca -> -alU aq, cb -> bq, cc -> beU - alU bq};   (* spin constants of x81, as x86 *)

res = Association[Table[ch -> Module[{fs = FileNames["d*.m", odir <> "raw0_" <> ch <> "_XX"], k0},
      k0 = Association[Table[lab -> Together[Total[Function[f, With[{r = Get[f]},
              r["tree"] Total[#[[2]] & /@ Lookup[r["num"], lab, {}]]]] /@ fs] /. spinR], {lab, {"G", "PP"}}]];
      Print[ch, ": ", Length[fs], " diagrams; pole orders at s23 = 0: ", Map[Exponent[Denominator[#], s23] &, k0]];
      Map[Factor[Together[(Limit[s23 #, s23 -> 0] /. {Q2 -> 1, D -> 4 - 2 eps})]] &, k0]], {ch, {"qq"}}]];
Put[res, odir <> "born_fc_xx.m"];
Do[Print[ch, " ", lab, ": ", InputForm[res[ch][lab]]], {ch, Keys[res]}, {lab, {"G", "PP"}}];
lcb = Get[odir <> "bornXX.m"] /. Q2 -> 1;
Print["ratio to bornXX.m at leading N (qq): ", Table[lab -> Factor[Together[Limit[res["qq"][lab]/SUNN, SUNN -> Infinity]/lcb[lab]]], {lab, {"G", "PP"}}]];
