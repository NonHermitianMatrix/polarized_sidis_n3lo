(* x89g_Kfam (2026-12-18, notes item 245) = the amplitude part of x89_Kfam for the gluon channels: kf/<fam><GF_TAG>/K_amp<suf>.txt ->
   Kfam_g/<fam><GF_TAG><suf>.m = <|"Masters", "K", "new"|>; "new" = the masters that are not masters of the production file
   Kfam/<fam><suf>.m (all of them if that file does not exist).  d -> 4 - 2 eps, Q2 = 1, normalisation of x86. *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]];
gtag = Environment["GF_TAG"]; If[! StringQ[gtag] || gtag === "", Print["GF_TAG not set"]; Exit[2]]; k = odir <> "kf/" <> fam <> gtag <> "/";
suf = Environment["RAT_SUF"] /. $Failed -> "";
amap = Get[k <> "amp_map.m"];
ToExpression[Import[k <> "K_amp" <> suf <> ".txt", "Text"]];
dv = Cases[DownValues[CO], HoldPattern[Verbatim[HoldPattern][CO[AMP[p__Integer], m_]] :> v_] :> {FromDigits[{p}], m, v}];
masters = Union[dv[[All, 2]]];
pos = Association[Thread[masters -> Range[Length[masters]]]];
KA = Association[Table[amap[[p]] -> Module[{v = ConstantArray[0, Length[masters]]},
      Do[If[x[[1]] == p, v[[pos[x[[2]]]]] = Together[x[[3]] /. d -> 4 - 2 eps]], {x, dv}]; v], {p, Length[amap]}]];
old = With[{f = odir <> "Kfam/" <> fam <> suf <> ".m"}, If[FileExistsQ[f], Get[f]["Masters"], {}]];
new = Complement[masters, old];
If[! DirectoryQ[odir <> "Kfam_g"], CreateDirectory[odir <> "Kfam_g"]];
Put[<|"Masters" -> masters, "K" -> KA, "new" -> new|>, odir <> "Kfam_g/" <> fam <> gtag <> suf <> ".m"];
Print[fam, gtag, ": masters ", Length[masters], ", AMP ", Length[amap], ", coefficients ", Length[dv], ", lines of the masters ",
  Sort[Tally[Count[List @@ #, _?Positive] & /@ masters]]];
Print[fam, gtag, ": production masters ", Length[old], "; masters here that are not production masters: ", Length[new], " ", InputForm[new]];
