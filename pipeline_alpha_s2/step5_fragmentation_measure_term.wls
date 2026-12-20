(* n09d: the fragmentation-measure term: receipt vs 2 ln z * N * Prefactor * (FF route convolutions at D = 4), route by route *)
$HistoryLength = 0;
PrependTo[$Path, "/u/home/r/rushil/.Mathematica/Applications"]; $FeynCalcStartupMessages = False; Get["FeynCalc`"];
base = "/u/scratch/r/rushil/sidis_full/polarized_SIDIS/Hqq/";
W = {{0, 1/2, 1/2}, {2 Q^2/(Q^2 + s), Q^2/(Q^2 + s), Q^2/(Q^2 + s)}}; norm = eq^2 (4 Pi alphaS)^2/(16 Pi^4);
s11 = Get[base <> "s11_result/s11_result.wl"]; pref = s11["Prefactor"]; rc = s11["RouteConvolutionsD"];
rec = Get[base <> "s17_ff_measure_result/s17_result_F1.wl"];
Print["rule: ", rec["Rule"]]; Print["note: ", rec["Note"]];
Print[Import[base <> "s17_ff_measure_result/s17_check.log", "Text"]];
pt = {Q -> 13/11, s -> 3, t -> -17/7, s23 -> 2/5, omega -> 4/7, SUNN -> 3, Nf -> 5, mu -> 7/5, B -> 1/2, eq -> 2/3, alphaS -> 3/10};
prj[arr_, h_, j_] := Sum[(W[[h, a]] /. pt) arr[[a, j, j]], {a, 3}];
Do[Print["spin ", j, ": receipt ", N[rec["Correction"]["F1"][[j, j]] /. pt, 12],
   Table["  " <> r <> " " <> ToString[N[2 Log[(s - s23)/s] norm pref prj[rc[r]["Regular"] /. D -> 4, 1, j] /. pt, 12]], {r, Keys[rc]}]], {j, 4}];
hat = Get[base <> "s15_result/s15_F1_hat.wl"];
Print["hat Regular(+1) U: ", N[hat["NLO"][1]["Regular"][[1, 1]] /. pt, 12], "  d/dln mu^2: ", N[mu/2 D[hat["NLO"][1]["Regular"][[1, 1]], mu] /. pt, 12]];
Print["-N pref conv4 total U: ", N[-norm pref prj[Total[(rc[#]["Regular"] /. D -> 4) & /@ Keys[rc]], 1, 1] /. pt, 12]];
