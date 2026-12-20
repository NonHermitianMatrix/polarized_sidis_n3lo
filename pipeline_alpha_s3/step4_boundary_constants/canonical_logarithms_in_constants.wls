(* x336_logcanon (2026-12-17, notes item 244(ag)): the step-4 constants "c" of Kfam/<F>_sl_c166q.m with every Log[rational] written on the
   prime logarithms (Log[81] -> 4 Log[3], Log[2401/324] -> 4 Log[7] - 2 Log[2] - 4 Log[3]) and expanded.  The eps series of the endpoint
   term of the inverted box form (x330) leaves products like Log[2] Log[81] - (1/3) Log[8] Log[81]: exact zeros that N cannot certify
   (N::meprec); in the transport their uncertainty is multiplied by the large column entries.  An identity on exact numbers; the old
   file is kept as <F>_sl_c166q.m.pre_logcanon.  usage: canonical_logarithms_in_constants.wls F *)
$HistoryLength = 0; t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
odir = "/u/scratch/r/rushil/detector_test/nnlo/"; $MaxExtraPrecision = 4000;
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; F = args[[1]];
file = odir <> "Kfam/" <> F <> "_sl_c166q.m"; bak = file <> ".pre_logcanon";
If[FileExistsQ[bak], Print["backup exists: ", bak]; Exit[2]];
cf = Get[file]; c0 = cf["c"];
ratQ[q_] := MatchQ[q, _Integer | _Rational] && q > 0;
lx[q_] := Total[#2 Log[#1] & @@@ FactorInteger[q]];
fix[x_List] := fix /@ x; fix[x_Association] := fix /@ x;
fix[x_] := Expand[x /. Log[q_?ratQ] :> lx[q]];
logs[x_] := Union[Cases[x, Log[q_?ratQ] :> q, Infinity]];
stamp[F, ": logarithms before ", logs[c0]];
c1 = fix[c0];
stamp["logarithms after ", logs[c1], "; leaves ", LeafCount[c0], " -> ", LeafCount[c1]];
(* numerical identity on the entries without words (pure numbers); entries with words are compared coefficient by coefficient by Expand *)
lv0 = Flatten[{c0 /. a_Association :> Values[a]}]; lv1 = Flatten[{c1 /. a_Association :> Values[a]}];
If[Length[lv0] =!= Length[lv1], Print["structure changed"]; Exit[3]];
dif = Table[If[lv0[[i]] === lv1[[i]], 0, With[{d = Quiet[N[lv0[[i]] - lv1[[i]] /. G1[_] :> 1/7, 40]]}, Abs[d]]], {i, Length[lv0]}];
stamp["entries ", Length[lv0], ", changed ", Count[MapThread[UnsameQ, {lv0, lv1}], True], ", exact zeros produced ", Count[MapThread[#1 =!= 0 && #2 === 0 &, {lv0, lv1}], True],
  "; largest |old - new| (numerical) ", N[Max[dif], 3]];
If[Max[dif] > 10^-30, Print["not an identity"]; Exit[4]];
CopyFile[file, bak]; Put[Append[cf, "c" -> c1], file <> ".tmp" <> ToString[$ProcessID]]; RenameFile[file <> ".tmp" <> ToString[$ProcessID], file, OverwriteTarget -> True];
stamp["written ", file]; Print["done"];
