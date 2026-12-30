(* z8_test (2026-12-28): order alphaS, gamma5 insertion of z8_raw on the open quark line against the helicity blocks, D = 4, at rational kinematics:
   massless quark, chirality conserved: WU = EI-type block of the line's helicity; WI (or WO) with the polarized quark = UU; WH(qq) = EI.  Prints the ratios. *)
D0 = "/path/to/workdir/detector_test/nnlo/"; Get[D0 <> "zblk.m"]; k = {Q2 -> 1, s -> 27/10, t -> -13/20};
raw[tag_, lab_] := Module[{fs = FileNames["d*.m", D0 <> "raw0_" <> tag], k0},
   k0 = Together[s23 Total[Function[f, With[{r = Get[f]}, r["tree"] Total[#[[2]] & /@ Lookup[r["num"], lab, {}]]]] /@ fs] /. Thread[{ca, cb, cc} -> zspin[tag]] /. k];
   Together[(k0 /. s23 -> 0) /. D -> 4]];
{xh, zh} = {1/(1 + s), (1 + s + t)/(1 + s)} /. k; P = Sqrt[zh (zh - 1 - t) /. k]; mv = -s t/(1 + s + t) /. k; N3 = 2 xh/P;
pr[n_, a_, b_] := Print[n, ": ", InputForm[Table[If[TrueQ[b[[i]] == 0], {a[[i]], 0}, Simplify[a[[i]]/b[[i]]]], {i, Length[a]}]]];
ee = {"EP", "EK"}; ss = {"G", "PP", "PK", "KK"}; uu[ch_] := {raw[ch <> "_UU", "G"], raw[ch <> "_UU", "PP"], raw[ch <> "_UUz", "PK"], raw[ch <> "_UUz", "KK"]};
Do[pr[ch <> " WU N3 / (EI/Sqrt[mv])", N3 (raw[ch <> "_WU", #] & /@ ee), (raw[ch <> "_EI", #] & /@ ee)/Sqrt[mv]], {ch, {"qq", "qg"}}];
pr["gq WU N3 / (EO/Sqrt[mv])", N3 (raw["gq_WU", #] & /@ ee), (raw["gq_EO", #] & /@ ee)/Sqrt[mv]];
Do[pr[ch <> " WI N3/Sqrt[mv] / UU", N3/Sqrt[mv] (raw[ch <> "_WI", #] & /@ ss), uu[ch]], {ch, {"qq", "qg"}}];
Do[pr[ch <> " WO N3/Sqrt[mv] / UU", N3/Sqrt[mv] (raw[ch <> "_WO", #] & /@ ss), uu[ch]], {ch, {"qq", "gq"}}];
pr["qg WO N3 / HM", N3/Sqrt[mv] (raw["qg_WO", #] & /@ {"PK", "KK"}), (raw["qg_HMz", #] & /@ {"PK", "KK"})/mv];
pr["gq WI N3 / HM", N3/Sqrt[mv] (raw["gq_WI", #] & /@ {"PK", "KK"}), (raw["gq_HMz", #] & /@ {"PK", "KK"})/mv];
pr["qq (WH/mv - WU) N3 / (EI/Sqrt[mv])", N3 (raw["qq_WH", #]/mv - raw["qq_WU", #] & /@ ee), (raw["qq_EI", #] & /@ ee)/Sqrt[mv]];
pr["qg WH N3/mv / (EO/Sqrt[mv])", N3/mv (raw["qg_WH", #] & /@ ee), (raw["qg_EO", #] & /@ ee)/Sqrt[mv]];
pr["gq WH N3/mv / (EI/Sqrt[mv])", N3/mv (raw["gq_WH", #] & /@ ee), (raw["gq_EI", #] & /@ ee)/Sqrt[mv]];
Print["done"];
