(* write_starting_values.wls: Writes results/alpha_s3/starting_values/. *)
(* write_starting_values.wls (2027-01-01): starting values for the public copy: discontinuities of the master integrals of all families at s = 3, t = -1/2, s23 = 1/3
   -> cl3/startvals/<F>.json: masters (Kira names), lowest eps order, per master the list over the eps orders of {re, im} as strings (at most 50 digits) *)
odir = "/path/to/workdir/detector_test/nnlo/"; fams = StringSplit[Import[odir <> "fams_all.txt", "Text"]]; CreateDirectory[odir <> "cl3/startvals", CreateIntermediateDirectories -> True];
num[x_] := With[{r = Re[x], i = Im[x]}, one /@ {r, i}];
one[x_] := If[x == 0, "0", With[{p = Min[50, Floor[Precision[x]]]}, If[p < 1, "0", ToString[CForm[N[x, p]]]]]];
go[fam_] := Module[{disc = Get[odir <> "Kfam/" <> fam <> "_sl_disc.m"], suf, trn, trf, r0, S, f, lo, hi},
   suf = If[! MemberQ[{"F21", "F37"}, fam] && FileExistsQ[odir <> "Kfam/" <> fam <> "_sl_nb.m"] && FileExistsQ[odir <> "Kfam/" <> fam <> "_slnb_tr200.m"], "_slnb", "_sl"];
   trn = odir <> "Kfam/" <> fam <> suf <> "_tr200.m.hz100"; trf = Get[trn]; r0 = trf["res"][1/3];
   lo = trf["kmin"] + trf["shift"] - r0["pT"]; hi = trf["kmax"] + trf["shift"] - r0["pT"]; f = r0["f"];
   S = If[suf === "_slnb", Range[Length[disc["Idx"]]], Get[odir <> "Kfam/" <> fam <> "_sl_gframe.m"]["S"]];
   If[Length[f] =!= Length[S] || Length[First[f]] =!= hi - lo + 1, Print["FAIL ", fam, " ", Dimensions[f], " ", Length[S], " ", {lo, hi}]; Exit[2]];
   Export[odir <> "cl3/startvals/" <> fam <> ".json", {"family" -> fam, "point" -> {"3", "-1/2", "1/3"}, "eps_lowest_order" -> lo, "masters" -> (ToString[InputForm[#]] & /@ disc["Masters"][[S]]), "values" -> Map[num, f, {2}]}, "JSON", "Compact" -> True];
   Print[fam, " masters ", Length[S], " orders ", {lo, hi}, " least digits at eps^0 and below ", With[{g = Select[Flatten[f[[All, 1 ;; Max[1, Min[hi, 0] - lo + 1]]]], # != 0 &]}, If[g === {}, "-", Round[Min[Precision /@ g]]]]]];
LaunchKernels[7]; DistributeDefinitions[go, num, one, odir]; ParallelMap[go, fams, Method -> "FinestGrained"]; Print["files ", Length[FileNames["*.json", odir <> "cl3/startvals"]]];
