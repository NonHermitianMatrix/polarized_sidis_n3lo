(* born_azimuthal.wls: Born functions of the azimuthal, lepton-spin and Z, W sets. *)
(* z_born (2026-12-28) = born_helicity for the z sets: Born shapes c = Res_{s23=0} of the tree forward functions raw0_<raw set>/, combined by zcomb of azimuthal_sets.m (signs
   included), channels qq, gq, qg.  usage: born_azimuthal.wls <set> ..  -> bornz_<set>.m = <|ch -> <|lab -> c|>|> *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/"; Get[odir <> "azimuthal_sets.m"];
spinR[tag_] := Thread[{ca, cb, cc} -> zspin[tag]];
craw[tag_, lab_] := craw[tag, lab] = Module[{fs = FileNames["d*.m", odir <> "raw0_" <> tag], k0},
    If[Length[fs] != 4, Print["FAIL: ", tag, " has ", Length[fs], " Born diagrams"]; Exit[1]];
    k0 = Together[Total[Function[f, With[{r = Get[f]}, r["tree"] Total[#[[2]] & /@ Lookup[r["num"], lab, {}]]]] /@ fs] /. spinR[tag]];
    k0 = Together[s23 k0]; If[Together[Denominator[k0] /. s23 -> 0] === 0, Print["FAIL: pole order"]; Exit[1]];   (* 1/(p.k) and ca, cb contain s23 too *)
    Factor[Together[(k0 /. s23 -> 0) /. {Q2 -> 1, D -> 4 - 2 eps}]]];
Do[res = Association[Table[ch -> Association[Table[lab -> Factor[Together[Sum[c[[2]] craw[c[[1]], lab], {c, zcomb[set][ch]}] /. mv -> -s t/(1 + s + t)]], {lab, zprj[set]}]], {ch, Intersection[{"qq", "gq", "qg"}, Keys[zcomb[set]]]}]];
  Put[res, odir <> "bornz_" <> set <> ".m"]; Print[set, ": ", InputForm[res]], {set, Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]}];
