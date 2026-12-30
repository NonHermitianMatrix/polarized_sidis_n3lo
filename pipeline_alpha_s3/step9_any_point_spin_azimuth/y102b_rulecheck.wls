(* y102b_rulecheck (2026-12-24): the rule of y102_split read off the stored master values.  For each of the twelve families with two pairs
   and each master of the subsystem S with a complete pair: predicted "absorptive part possible" = for a complete pair pi, the index
   vector holds one of the two-line cuts of the table for pi cut.  Stored: h = even part + i absorptive part (Kfam/<F>_ev517_<pt>.m).
   Printed per family: masters with a pair and no predicted cut whose |Im h| / max|h| exceeds 10^-12 (must be none), and the number of
   masters with a predicted cut and their smallest max|Im h| / max|h|.   usage: y102b_rulecheck.wls <pt> *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/"; $MaxExtraPrecision = 4000;
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; pt = args[[1]];
hard = <|"F12" -> {{{2, 4}, {6, 8}}, {{5, 8}, {5, 9}}, {{1, 4}, {1, 9}}}, "F150" -> {{{2, 4}, {6, 8}}, {{5, 8}, {5, 9}}, {{1, 4}, {1, 9}}},
   "F22" -> {{{2, 4}, {6, 8}}, {{5, 8}, {5, 9}}, {{1, 4}, {1, 9}}}, "F16" -> {{{2, 4}, {5, 8}}, {}, {{1, 4}, {1, 9}}}, "F20" -> {{{2, 4}, {5, 8}}, {}, {{1, 4}, {1, 9}}},
   "F26" -> {{{2, 4}, {5, 8}}, {}, {{1, 4}, {1, 9}}}, "F29" -> {{{2, 4}, {5, 8}}, {}, {{1, 4}, {1, 9}}}, "F18" -> {{{2, 4}, {5, 7}}, {{5, 8}, {8, 9}}, {{1, 4}, {1, 9}}},
   "F42" -> {{{1, 4}, {5, 8}}, {}, {}}, "P1" -> {{{1, 4}, {5, 8}}, {{5, 7}, {7, 9}}, {{1, 3}, {3, 9}}}, "P2" -> {{{1, 4}, {5, 8}}, {}, {}},
   "P3" -> {{{3, 4}, {7, 8}}, {{5, 7}, {5, 9}}, {{1, 3}, {1, 9}}}|>;
hasCut[iv_, cuts_] := AnyTrue[cuts, (iv[[#[[1]]]] > 0 && iv[[#[[2]]]] > 0) &];
nf[xx_] := ToString[NumberForm[N[xx, 4], 4]];
tot = {0, 0, 0};
Do[Module[{e = Get[odir <> "Kfam/" <> fam <> "_ev517_" <> pt <> ".m"], ms = Get[odir <> "Kfam/" <> fam <> "_sl_disc.m"]["Masters"], hd = hard[fam], bad = {}, nPred = 0, nNo = 0, minPred = Infinity, zeroPred = {}},
   Do[Module[{iv = List @@ ms[[im]], vals, sc, rat, hp, pred},
      hp = (iv[[#[[1]]]] > 0 && iv[[#[[2]]]] > 0) & /@ hd[[1]];
      If[Or @@ hp,
       vals = Cases[Normal[e["h"]], ({im, ord_} -> v_) :> v]; sc = Max[Append[Abs[vals], 10^-30]]; rat = Max[Append[Abs[Im[vals]], 0]]/sc;
       pred = (hp[[1]] && hasCut[iv, hd[[2]]]) || (hp[[2]] && hasCut[iv, hd[[3]]]);
       If[pred, nPred++; minPred = Min[minPred, rat]; If[rat < 10^-12, AppendTo[zeroPred, iv]],
        nNo++; If[! TrueQ[rat < 10^-12], AppendTo[bad, {iv, rat}]]]]], {im, e["S"]}];
   tot += {nPred, nNo, Length[bad]};
   Print[fam, ": masters with a pair and a predicted cut ", nPred, " (smallest max|Im h|/max|h| ", nf[minPred], "; of them without an absorptive part ", Length[zeroPred], ")",
    "; with a pair and no predicted cut ", nNo, ", of them with an absorptive part: ", Length[bad]];
   If[Length[zeroPred] > 0, Print["   predicted cut but Im h = 0: ", InputForm[zeroPred]]];
   Scan[Print["   VIOLATION ", InputForm[#[[1]]], " |Im h|/|h| = ", nf[#[[2]]]] &, bad]], {fam, Keys[hard]}];
Print["total {predicted cut, no predicted cut, violations}: ", tot];
Print["done"];
