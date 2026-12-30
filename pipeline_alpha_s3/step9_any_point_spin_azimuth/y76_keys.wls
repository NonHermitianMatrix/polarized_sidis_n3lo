(* y76_keys (2026-12-24): the family integrals that occur in a mapped set, without any sum.
   usage: y76_keys.wls <set, e.g. qq_HH> <bucket 0..15> [todd]
   Reads pf_raw_<set>/d####_b<k>.wxf (entries {key, value}, key = {family, projection, index vector}) and writes
   allch_e/keys_<set>/b<k>.txt, one line <family>[i1,...,i9] per distinct integral.
   With "todd": the integrals of the T-odd sums of y50_famsum (one-cut diagrams, entries with non-zero weight only, and the two-cut
   files of pf_raw_<set>_dc), written to allch_e/keys_<set>_todd/.
   Why: the amplitude equations of every block built from this set (x88g_ratsetup_family on the sums of y48b or y50) contain only
   integrals of this list, and the Kira selection of a block depends on the SET of integrals, not on their coefficients.  So the
   selection can be made while the sums (1.3 to 1.6 hours) run.  The inputs must be complete, as in y48b_famsum and y50_famsum. *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; set = args[[1]]; kb = args[[2]]; todd = Length[args] > 2 && args[[3]] === "todd";
pfd = odir <> "pf_raw_" <> set <> "/"; pfc = odir <> "pf_raw_" <> set <> "_dc/"; bk = "_b" <> kb <> ".wxf";
seen = <||>;
If[! todd,
  raw = FileNames["d*.m", odir <> "raw_" <> set];
  nd = Length[FileNames["d*.done", pfd]]; nz = Length[FileNames["d*.zero", pfd]];
  files = FileNames["d*" <> bk, pfd];
  Print[set, ": ", nd, " mapped + ", nz, " empty of ", Length[raw], " raw diagrams; bucket ", kb, ": ", Length[files], " files"];
  If[nd + nz != Length[raw] || Length[files] != nd, Print["FAIL: map incomplete"]; Exit[1]];
  Do[With[{dd = Import[ff, "WXF"]}, If[! ListQ[dd], Print["FAIL: unreadable ", ff]; Exit[1]];
     Scan[(seen[{#[[1, 1]], #[[1, 3]]}] = True) &, dd]], {ff, files}],
  (* the selection of y50_famsum, copied: cut classes, family pairs and the weight *)
  ch = First[StringSplit[set, "_"]];
  cutL = Association[(With[{p = StringSplit[#, ":"]}, ToExpression[p[[1]]] -> StringCases[If[Length[p] > 1, p[[2]], ""], l : ("L" | "R" | "A") ~~ "{" :> l]]) & /@
     Select[StringSplit[Import[odir <> "orient/cuts_" <> ch <> ".txt", "Text"], "\n"], StringLength[#] > 0 &]];
  one = Select[cutL, MatchQ[#, {"L"} | {"R"}] &]; two = Select[cutL, MemberQ[{{"L", "R"}, {"A", "L"}, {"A", "R"}}, Sort[#]] &];
  dn[n_] := "d" <> IntegerString[n, 10, 4];
  miss = Join[Select[Keys[one], ! FileExistsQ[pfd <> dn[#] <> ".done"] && ! FileExistsQ[pfd <> dn[#] <> ".zero"] &],
    Select[Keys[two], ! FileExistsQ[pfc <> dn[#] <> ".done"] && ! FileExistsQ[pfc <> dn[#] <> ".zero"] &]];
  Print[set, " (T-odd): diagrams with one cut ", Length[one], ", with two ", Length[two], "; bucket ", kb];
  If[miss =!= {}, Print["FAIL: map incomplete for ", Length[miss], " diagrams, e.g. ", Take[miss, UpTo[5]]]; Exit[1]];
  fams = Get[odir <> "allch_e/families.m"]; cXp = {1, 1, -1};
  famPairs[name_] := famPairs[name] = With[{fl = fams[name]}, Select[Subsets[Range[9], {2}], fl[[#[[1]], 1]] == fl[[#[[2]], 1]] && MemberQ[{cXp, -cXp}, fl[[#[[2]], 2]] - fl[[#[[1]], 2]]] &]];
  wgt[name_, iv_] := With[{fp = famPairs[name]}, Which[fp === {}, 0, iv[[fp[[1, 1]]]] > 0 && iv[[fp[[1, 2]]]] > 0, 1,
      Length[fp] > 1 && iv[[fp[[2, 1]]]] > 0 && iv[[fp[[2, 2]]]] > 0, -1, True, 0]];
  Do[If[FileExistsQ[pfd <> dn[nn] <> ".done"], With[{dd = Import[pfd <> dn[nn] <> bk, "WXF"]},
      If[! ListQ[dd], Print["FAIL: unreadable ", dn[nn], bk]; Exit[1]];
      Scan[If[wgt[#[[1, 1]], #[[1, 3]]] != 0, seen[{#[[1, 1]], #[[1, 3]]}] = True] &, dd]]], {nn, Keys[one]}];
  Do[If[FileExistsQ[pfc <> dn[nn] <> ".done"], With[{dd = Import[pfc <> dn[nn] <> bk, "WXF"]},
      If[! ListQ[dd], Print["FAIL: unreadable ", dn[nn], bk, " (two cuts)"]; Exit[1]];
      Scan[(seen[{#[[1, 1]], #[[1, 3]]}] = True) &, dd]]], {nn, Keys[two]}]];
keys = Sort[Keys[seen]];
If[keys === {} || ! AllTrue[keys, StringQ[#[[1]]] && VectorQ[#[[2]], IntegerQ] &], Print["FAIL: no keys or keys of another form, e.g. ", InputForm[Take[keys, UpTo[1]]]]; Exit[1]];
out = odir <> "allch_e/keys_" <> set <> If[todd, "_todd", ""] <> "/"; If[! DirectoryQ[out], Quiet[CreateDirectory[out]]];
Export[out <> "b" <> kb <> ".txt.tmp", StringRiffle[(#[[1]] <> "[" <> StringRiffle[ToString /@ #[[2]], ","] <> "]") & /@ keys, "\n"] <> "\n", "Text"];
If[FileExistsQ[out <> "b" <> kb <> ".txt"], DeleteFile[out <> "b" <> kb <> ".txt"]]; RenameFile[out <> "b" <> kb <> ".txt.tmp", out <> "b" <> kb <> ".txt"];
Print["written ", Length[keys], " integrals of ", Length[Union[keys[[All, 1]]]], " families  [", Round[AbsoluteTime[] - t0], " s]"];
