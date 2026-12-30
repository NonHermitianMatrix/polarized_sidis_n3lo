(* y98_split (2026-12-24, notes: T-odd assembly, two causes): the T-odd family sums of y50_famsum.wls split by the pairs of the index
   vector, for the families with two pairs.
   Entries with exactly one complete pair: coefficient times zeta (+1 first pair, -1 second pair).  The weight is then the sign of the
   diagram's cut alone, and the function on the integral is A = absorptive part of the stored master function, which is even under the
   exchange of the pairs and so valid in the reduction with all symmetries.  Output allch_e/fs_<ch>_<T>a_sm/<F>.m.
   Entries with both pairs complete (they come from the two-cut diagrams; function Z = Y'(pair 1) - Y'(pair 2), odd under the exchange):
   unchanged, output allch_e/fs_<ch>_<T>z_sm/<F>.m.
   usage: y98_split.wls <ch> <T>     (gg TS | gg TA | gq TM | qg TM) *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; ch = args[[1]]; sp = args[[2]];
in = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> "_sm/"; oa = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> "a_sm/"; oz = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> "z_sm/";
If[! DirectoryQ[in], Print["FAIL: no directory ", in]; Exit[1]];
Scan[If[! DirectoryQ[#], CreateDirectory[#]] &, {oa, oz}];
famsDef = Get[odir <> "allch_e/families.m"]; cXp = {1, 1, -1};
prsOf[fam_] := With[{fl = famsDef[fam]}, Select[Subsets[Range[9], {2}], fl[[#[[1]], 1]] == fl[[#[[2]], 1]] && MemberQ[{cXp, -cXp}, fl[[#[[2]], 2]] - fl[[#[[1]], 2]]] &]];
(* 1: first pair only, 2: second pair only, 3: both, 0: none *)
cls[iv_, pr_] := Boole[iv[[pr[[1, 1]]]] > 0 && iv[[pr[[1, 2]]]] > 0] + 2 Boole[iv[[pr[[2, 1]]]] > 0 && iv[[pr[[2, 2]]]] > 0];
files = Sort[Select[FileNames["*.m", in], FileBaseName[#] =!= "norm" &]];
Print[ch, " ", sp, ": family files ", Length[files]];
nTwo = 0; totals = {0, 0, 0, 0};
Do[Module[{fam = FileBaseName[file], pr, res, cnt = {0, 0, 0, 0}, ra, rz, secs = <||>, ivz = <||>, mixed},
   pr = prsOf[fam];
   If[Length[pr] == 2, nTwo++;
    res = Get[file]; If[! AssociationQ[res], Print["FAIL: unreadable ", file]; Exit[1]];
    (* lines of the family whose loop part is that of neither pair (they tie the two loops), for the list of two-pair sectors *)
    mixed = With[{dr = famsDef[fam][[All, 1]]}, Select[Range[9], ! MemberQ[{dr[[pr[[1, 1]]]], dr[[pr[[2, 1]]]]}, dr[[#]]] &]];
    ra = Map[Function[mons, Map[Function[lst, Table[With[{c = cls[ent[[1]], pr]}, Switch[c, 1, cnt[[1]]++; ent, 2, cnt[[2]]++; {ent[[1]], -ent[[2]]}, 3, Nothing, _, cnt[[4]]++; Nothing]], {ent, lst}]], mons]], res];
    rz = Map[Function[mons, Map[Function[lst, Select[lst, cls[#[[1]], pr] == 3 &]], mons]], res];
    Scan[Function[mons, Scan[Function[lst, Scan[Function[ent, cnt[[3]]++; ivz[ent[[1]]] = 1; With[{sk = UnitStep[ent[[1]] - 1]}, secs[sk] = Lookup[secs, Key[sk], 0] + 1]], lst]], mons]], rz];
    totals += cnt;
    If[cnt[[1]] + cnt[[2]] > 0, Put[ra, oa <> fam <> ".m"]];
    If[cnt[[3]] > 0, Put[rz, oz <> fam <> ".m"]];
    Print[fam, ": pairs ", pr, "; entries first pair only ", cnt[[1]], ", second pair only ", cnt[[2]], ", both ", cnt[[3]], ", none ", cnt[[4]],
     "; distinct two-pair index vectors ", Length[ivz], "; lines tying the two loops ", mixed];
    If[cnt[[3]] > 0, Print["   two-pair sectors {lines, entries, a mixed line present}: ",
      InputForm[SortBy[KeyValueMap[{StringJoin[ToString /@ Flatten[Position[#1, 1]]], #2, IntersectingQ[Flatten[Position[#1, 1]], mixed]} &, secs], -#[[2]] &]]]]]], {file, files}];
If[FileExistsQ[in <> "norm.m"], Scan[Function[dd, If[! FileExistsQ[dd <> "norm.m"], CopyFile[in <> "norm.m", dd <> "norm.m"]]], {oa, oz}]];
Print["families with two pairs: ", nTwo, "; entries {first only, second only, both, none}: ", totals];
Print["done"];
