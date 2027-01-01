(* split_todd_by_cut_pairs.wls: Splits the T-odd sums by the pairs of cut lines. *)
(* run_split_todd (2026-12-24) = y98_split with the two-pair entries resolved by the cuts of the loop that is left when one pair is cut.
   With pair pi cut, the other loop has an absorptive part outside the s23 channel only through a two-line cut with positive invariant:
   the s channel, or the rescattering of the observed parton with one parton of the cut pair (table hard, from y101_hardcuts.py).
   For an entry with both pairs complete, H1 = the index vector has such a pair of lines for pair 1 cut, H2 the same for pair 2 cut:
     H1 and not H2:  Y'(pair 2) = 0,  Z = +A      (coefficient unchanged)
     H2 and not H1:  Y'(pair 1) = 0,  Z = -A      (coefficient times -1)
     neither:        Z = A = 0                    (dropped)
     both:           the split is not fixed by A  (written unchanged to the h set)
   Entries with one complete pair as in y98: coefficient times zeta (+1 first pair, -1 second pair), function A.
   Output: allch_e/fs_<ch>_<T>b_sm/<F>.m (function A on every entry) and allch_e/fs_<ch>_<T>h_sm/<F>.m (function Z, both loops absorptive).
   usage: split_todd_by_cut_pairs.wls <ch> <T>     (gg TS | gg TA | gq TM | qg TM) *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; ch = args[[1]]; sp = args[[2]];
in = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> "_sm/"; ob = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> "b_sm/"; oh = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> "h_sm/";
If[! DirectoryQ[in], Print["FAIL: no directory ", in]; Exit[1]];
Scan[If[! DirectoryQ[#], CreateDirectory[#]] &, {ob, oh}];
famsDef = Get[odir <> "allch_e/families.m"]; cXp = {1, 1, -1};
prsOf[fam_] := With[{fl = famsDef[fam]}, Select[Subsets[Range[9], {2}], fl[[#[[1]], 1]] == fl[[#[[2]], 1]] && MemberQ[{cXp, -cXp}, fl[[#[[2]], 2]] - fl[[#[[1]], 2]]] &]];
(* family -> {pairs, two-line cuts for pair 1 cut, two-line cuts for pair 2 cut}; output of y101_hardcuts.py *)
hard = <|"F12" -> {{{2, 4}, {6, 8}}, {{5, 8}, {5, 9}}, {{1, 4}, {1, 9}}}, "F150" -> {{{2, 4}, {6, 8}}, {{5, 8}, {5, 9}}, {{1, 4}, {1, 9}}},
   "F22" -> {{{2, 4}, {6, 8}}, {{5, 8}, {5, 9}}, {{1, 4}, {1, 9}}}, "F16" -> {{{2, 4}, {5, 8}}, {}, {{1, 4}, {1, 9}}}, "F20" -> {{{2, 4}, {5, 8}}, {}, {{1, 4}, {1, 9}}},
   "F26" -> {{{2, 4}, {5, 8}}, {}, {{1, 4}, {1, 9}}}, "F29" -> {{{2, 4}, {5, 8}}, {}, {{1, 4}, {1, 9}}}, "F18" -> {{{2, 4}, {5, 7}}, {{5, 8}, {8, 9}}, {{1, 4}, {1, 9}}},
   "F42" -> {{{1, 4}, {5, 8}}, {}, {}}, "P1" -> {{{1, 4}, {5, 8}}, {{5, 7}, {7, 9}}, {{1, 3}, {3, 9}}}, "P2" -> {{{1, 4}, {5, 8}}, {}, {}},
   "P3" -> {{{3, 4}, {7, 8}}, {{5, 7}, {5, 9}}, {{1, 3}, {1, 9}}}|>;
(* 1: first pair only, 2: second pair only, 3: both, 0: none *)
cls[iv_, pr_] := Boole[iv[[pr[[1, 1]]]] > 0 && iv[[pr[[1, 2]]]] > 0] + 2 Boole[iv[[pr[[2, 1]]]] > 0 && iv[[pr[[2, 2]]]] > 0];
hasCut[iv_, cuts_] := AnyTrue[cuts, (iv[[#[[1]]]] > 0 && iv[[#[[2]]]] > 0) &];
(* class of a two-pair entry: 1 Z = +A, 2 Z = -A, 0 Z = 0, 3 both loops absorptive *)
hcl[iv_, hd_] := Boole[hasCut[iv, hd[[2]]]] + 2 Boole[hasCut[iv, hd[[3]]]];
files = Sort[Select[FileNames["*.m", in], FileBaseName[#] =!= "norm" &]];
Print[ch, " ", sp, ": family files ", Length[files]];
nTwo = 0; totals = ConstantArray[0, 7];
Do[Module[{fam = FileBaseName[file], pr, res, cnt = ConstantArray[0, 7], rb, rh, secs = <||>, ivh = <||>, hd},
   pr = prsOf[fam];
   If[Length[pr] == 2, nTwo++;
    res = Get[file]; If[! AssociationQ[res], Print["FAIL: unreadable ", file]; Exit[1]];
    hd = Lookup[hard, fam, None];
    If[hd =!= None && hd[[1]] =!= pr, Print["FAIL: pairs of ", fam, " ", pr, " differ from the table ", hd[[1]]]; Exit[1]];
    (* counters: 1 first pair only, 2 second pair only, 3 none, 4 two pairs Z = +A, 5 two pairs Z = -A, 6 two pairs Z = 0, 7 two pairs both loops *)
    rb = Map[Function[mons, Map[Function[lst, Table[With[{cpr = cls[ent[[1]], pr]}, Switch[cpr, 1, cnt[[1]]++; ent, 2, cnt[[2]]++; {ent[[1]], -ent[[2]]},
           3, If[hd === None, Print["FAIL: two-pair entry in ", fam, ", which is not in the table"]; Exit[1]];
              Switch[hcl[ent[[1]], hd], 1, cnt[[4]]++; ent, 2, cnt[[5]]++; {ent[[1]], -ent[[2]]}, 0, cnt[[6]]++; Nothing, _, Nothing], _, cnt[[3]]++; Nothing]], {ent, lst}]], mons]], res];
    rh = If[hd === None, <||>, Map[Function[mons, Map[Function[lst, Select[lst, (cls[#[[1]], pr] == 3 && hcl[#[[1]], hd] == 3) &]], mons]], res]];
    Scan[Function[mons, Scan[Function[lst, Scan[Function[ent, cnt[[7]]++; ivh[ent[[1]]] = 1; With[{sk = UnitStep[ent[[1]] - 1]}, secs[sk] = Lookup[secs, Key[sk], 0] + 1]], lst]], mons]], rh];
    totals += cnt;
    If[cnt[[1]] + cnt[[2]] + cnt[[4]] + cnt[[5]] > 0, Put[rb, ob <> fam <> ".m"]];
    If[cnt[[7]] > 0, Put[rh, oh <> fam <> ".m"]];
    Print[fam, ": pairs ", pr, "; entries first pair only ", cnt[[1]], ", second pair only ", cnt[[2]], ", none ", cnt[[3]], "; two pairs: Z = +A ", cnt[[4]], ", Z = -A ", cnt[[5]],
     ", Z = 0 ", cnt[[6]], ", both loops absorptive ", cnt[[7]], " (distinct index vectors ", Length[ivh], ")"];
    If[cnt[[7]] > 0, Print["   sectors with both loops absorptive {lines, entries}: ",
      InputForm[SortBy[KeyValueMap[{StringJoin[ToString /@ Flatten[Position[#1, 1]]], #2} &, secs], -#[[2]] &]]];
     Print["   their index vectors: ", InputForm[Sort[Keys[ivh]]]]]]], {file, files}];
If[FileExistsQ[in <> "norm.m"], Scan[Function[dd, If[! FileExistsQ[dd <> "norm.m"], CopyFile[in <> "norm.m", dd <> "norm.m"]]], {ob, oh}]];
Print["families with two pairs: ", nTwo, "; entries {first only, second only, none, two pairs +A, two pairs -A, two pairs 0, two pairs both loops}: ", totals];
Print["done"];
