(* merge_azimuthal.wls: Joins the parts of these sums, family by family. *)
(* z_merge (2026-12-28) = merge step of z_famsum2.wls, family by family in parallel processes; integrals without a cut set (cut_sets.txt) are dropped (parts written by the old sum_azimuthal still
   contain them; write_amplitude_equations.wls drops them in any case).  Same output files.
   usage: merge_azimuthal.wls <ch> <spin> <nw> <k> <K>   families k, k + K, .. (ordered by size)  |  merge_azimuthal.wls <ch> <spin> <nw> final <K>   count check, norm.m, removal of the parts. *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; {ch, sp} = args[[1 ;; 2]]; nw = ToExpression[args[[3]]]; kk = ToExpression[args[[5]]];
out = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> "_sm" <> (Environment["FS_TAG"] /. $Failed -> "") <> "/"; nrm = If[MemberQ[{"gq", "gg"}, ch], (SUNN^2 - 1) (D - 2), 2 SUNN]; cvars = {SUNN, Nf, cm1, cm2, ca, cb, cc};
mk = Table[out <> "parts/done_p" <> ToString[i] <> ".m", {i, nw}]; If[! AllTrue[mk, FileExistsQ], Print["FAIL: missing parts"]; Exit[1]];
mkv = Get /@ mk; If[Union[mkv[[All, 2]]] =!= {nw}, Print["FAIL: parts of a different run"]; Exit[1]];
pfl = FileNames["*_p*.wxf", out <> "parts"]; famOf[f_] := StringReplace[FileNameTake[f], RegularExpression["_p[0-9]+\\.wxf$"] -> ""]; byF = GroupBy[pfl, famOf];
If[args[[4]] === "final",
  cnt = Table[out <> "parts/merged_" <> ToString[k] <> ".m", {k, kk}]; If[! AllTrue[cnt, FileExistsQ], Print["FAIL: a merge process did not finish"]; Exit[1]];
  cv = Get /@ cnt; If[Total[cv[[All, 1]]] != Total[mkv[[All, 3]]] || Sort[Join @@ cv[[All, 3]]] =!= Sort[Keys[byF]], Print["FAIL: ", Total[cv[[All, 1]]], " read, ", Total[mkv[[All, 3]]], " written by the parts"]; Exit[1]];
  Do[If[FileExistsQ[out <> f <> ".m"] && ! StringMatchQ[StringTrim[RunProcess[{"tail", "-c", "20", out <> f <> ".m"}, "StandardOutput"]], ___ ~~ "|>"], Print["FAIL: truncated ", f]; Exit[1]], {f, Keys[byF]}];
  Put[<|"norm" -> nrm, "vars" -> cvars|>, out <> "norm.m"]; If[! AssociationQ[Quiet[Get[out <> "norm.m"]]], Print["FAIL: norm.m not written (quota?)"]; Exit[1]]; DeleteFile /@ Join[pfl, mk, cnt];
  Print["done: ", Total[cv[[All, 1]]], " family integrals read, ", Total[cv[[All, 2]]], " with a cut, ", Length[byF], " families"]; Exit[0]];
cutL = Association[(First[#] -> (Function[st, ToExpression /@ Characters[st]] /@ Drop[#, 3])) & /@ (StringSplit /@ Select[StringSplit[Import[odir <> "logs_x01/family_lists/cut_sets.txt", "Text"], "\n"], StringTrim[#] =!= "" &])];
cutQ[fam_, a_] := ! KeyExistsQ[cutL, fam] || AnyTrue[cutL[fam], Function[cs, AllTrue[cs, Function[ln, a[[ln]] > 0]]]];
k0 = ToExpression[args[[4]]]; fms = With[{l = Keys[ReverseSort[Total[FileByteCount /@ #] & /@ byF]]}, l[[Range[k0, Length[l], kk]]]];   (* empty if there are fewer families than processes *)
  nR = 0; nC = 0;
Do[Module[{its, res},
   its = Join @@ (Import[#, "WXF"] & /@ byF[fam]); nR += Length[its]; its = Select[its, cutQ[fam, #[[1, 3]]] &]; nC += Length[its];
   res = Association[KeyValueMap[Function[{lab, its2}, lab -> GroupBy[Flatten[Function[it, ({#[[1]], {it[[1, 3]], #[[2]]}} & /@ it[[2]])] /@ its2, 1], First -> Last]], GroupBy[its, #[[1, 2]] &]]];
   If[its === {}, If[FileExistsQ[out <> fam <> ".m"], DeleteFile[out <> fam <> ".m"]], Put[res, out <> fam <> ".m"]];
   Print["  ", fam, ": ", Length[its], " integrals  [", Round[AbsoluteTime[] - t0], " s]"]], {fam, fms}];
Put[{nR, nC, fms}, out <> "parts/merged_" <> ToString[k0] <> ".m"];
