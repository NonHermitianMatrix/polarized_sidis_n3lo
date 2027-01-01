(* merge_large_sets.wls: Joins the parts of a large set, family by family. *)
(* merge_large_sets (2026-12-24) = y86_fmerge with the cut applied when the family files are written (see the y86b comment). *)
(* y86_fmerge (2026-12-24) = the merge step of sum_linear_gluon_helicity.wls done family by family in parallel tasks.
   Measured: the merge of gg LO wrote its 164 family files one after another in 1 h 05 (text files, P1.m of qq HH is 970 MB); the
   families are independent.  Task a of NT writes the families number a, a + NT, .. of the sorted list; "finish" checks the counts of
   all tasks against the markers of the parts, writes norm.m and deletes the part files (as the end of the serial merge).
   usage: y86_fmerge.wls <ch> <spin> <a> <NT>  |  y86_fmerge.wls <ch> <spin> finish <NT>;  FS_TAG as sum_linear_gluon_helicity.wls. *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; ch = args[[1]]; sp = args[[2]]; nTask = ToExpression[args[[4]]];
out = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> "_sm" <> If[StringQ[Environment["FS_TAG"]], Environment["FS_TAG"], ""] <> "/";
nrm = If[MemberQ[{"gq", "gg"}, ch], (SUNN^2 - 1) (D - 2), 2 SUNN];
cvars = {SUNN, Nf, cm1, cm2, ca, cb, cc};
mk0 = FileNames["done_p*.m", out <> "parts"];
If[mk0 === {}, Print["FAIL: no part markers in ", out, "parts"]; Exit[1]];
nw = Get[First[mk0]][[2]];
mk = Table[out <> "parts/done_p" <> ToString[ip] <> ".m", {ip, nw}];
If[! AllTrue[mk, FileExistsQ], Print["FAIL: missing parts ", Select[mk, ! FileExistsQ[#] &]]; Exit[1]];
mkv = Get /@ mk; If[Union[mkv[[All, 2]]] =!= {nw}, Print["FAIL: parts of a different run"]; Exit[1]];
pfl = FileNames["*_p*.wxf", out <> "parts"]; fms = Union[StringReplace[FileNameTake[#], RegularExpression["_p[0-9]+\\.wxf$"] -> ""] & /@ pfl];
cntFile[ia_] := out <> "parts/merged_" <> ToString[ia] <> ".m";
(* y86b: the cut sets (cut_sets.txt: <fam> dep <n> <set> .., a set = digits of line numbers).  An entry on an integral without a cut set among
   its positive lines is not written (it vanishes on the cut; the row step drops it anyway).  Family without a line: written whole. *)
gcl = Association[Function[ln, With[{w = StringSplit[ln]}, First[w] -> (Function[st, ToExpression /@ Characters[st]] /@ Drop[w, 3])]] /@
    Select[StringSplit[Import[odir <> "logs_x01/family_lists/cut_sets.txt", "Text"], "\n"], StringLength[StringTrim[#]] > 0 &]];
cutQ[fam_, vec_] := With[{cl = Lookup[gcl, fam, None]}, cl === None || AnyTrue[cl, Function[cs, AllTrue[cs, Function[ln, vec[[ln]] > 0]]]]];
If[args[[3]] === "finish",
  cf = cntFile /@ Range[nTask];
  If[! AllTrue[cf, FileExistsQ], Print["FAIL: merge tasks without a count file: ", Select[Range[nTask], ! FileExistsQ[cntFile[#]] &]]; Exit[1]];
  cnt = Get /@ cf;
  If[Union[cnt[[All, 2]]] =!= {nTask}, Print["FAIL: count files of a different run"]; Exit[1]];
  If[Total[cnt[[All, 3]]] != Total[mkv[[All, 3]]], Print["FAIL: ", Total[cnt[[All, 3]]], " family integrals read, ", Total[mkv[[All, 3]]], " written by the parts"]; Exit[1]];
  If[Sort[Flatten[cnt[[All, 4]]]] =!= Sort[fms] || ! AllTrue[fms, FileExistsQ[out <> # <> ".m"] &], Print["FAIL: family files missing"]; Exit[1]];
  Put[<|"norm" -> nrm, "vars" -> cvars|>, out <> "norm.m"];
  DeleteFile /@ Join[pfl, mk, cf];
  Print["done: ", Total[cnt[[All, 3]]], " non-zero family integrals, ", Length[fms], " families  [", Round[AbsoluteTime[] - t0], " s]"]; Exit[0]];
ia = ToExpression[args[[3]]];
mine = If[ia > Length[fms], {}, fms[[ia ;; ;; nTask]]];
Print["merge task ", ia, " of ", nTask, ": ", Length[mine], " of ", Length[fms], " families, ", nw, " parts  [", Round[AbsoluteTime[] - t0], " s]"];
nAll = 0;
Do[Module[{its, res, tmp = out <> fam <> ".m.tmp" <> ToString[$ProcessID]},
   its = Join @@ (Import[#, "WXF"] & /@ Select[pfl, StringMatchQ[FileNameTake[#], fam ~~ "_p" ~~ DigitCharacter .. ~~ ".wxf"] &]);
   nAll += Length[its]; its = Select[its, cutQ[fam, #[[1, 3]]] &];
   res = Association[KeyValueMap[Function[{lab, its2}, lab -> GroupBy[Flatten[Function[it, ({#[[1]], {it[[1, 3]], #[[2]]}} & /@ it[[2]])] /@ its2, 1], First -> Last]],
      GroupBy[its, #[[1, 2]] &]]];
   Put[res, tmp]; If[FileExistsQ[out <> fam <> ".m"], DeleteFile[out <> fam <> ".m"]]; RenameFile[tmp, out <> fam <> ".m"];
   Print["  ", fam, ": ", Total[Length /@ Flatten[Values /@ Values[res], 1]], " entries on integrals with a cut  [", Round[AbsoluteTime[] - t0], " s]"]], {fam, mine}];
Put[{ia, nTask, nAll, mine}, cntFile[ia]];
Print["task done  [", Round[AbsoluteTime[] - t0], " s]"];
