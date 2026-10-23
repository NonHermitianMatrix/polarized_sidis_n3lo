(* s06 step 2d: d-factorizing master basis for the family FAMILY (s06_family.wl) with findFactorizedBasis.m (Usovitsch, arXiv:2002.08173,
   git 12238a2) driving Kira 3.1 at numerical sample points. Job file follows the package documentation
   (top sector, r = lines + 2, s = 1, dots d = 2 so that every candidate replacement master appears; rr129 used r = 11).
   The configuration is copied from the s05 Kira directory with Q2 renamed qq (Fermat rejects capital letters).
   Output: file "preferred" in the work directory = new basis, for Kira's preferred_masters. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
src = kiraSrc; wd = ffbDir;
If[!DirectoryQ[wd], CreateDirectory[FileNameJoin[{wd, "config"}], CreateIntermediateDirectories -> True];
  CopyFile[FileNameJoin[{src, "config", "integralfamilies.yaml"}], FileNameJoin[{wd, "config", "integralfamilies.yaml"}]];
  Export[FileNameJoin[{wd, "config", "kinematics.yaml"}],
    StringReplace[Import[FileNameJoin[{src, "config", "kinematics.yaml"}], "Text"], "Q2" -> "qq"], "Text"]];
pr["TOOL family ", famName, " (", kind, "), top sector ", topSector, " = ", topSectorInt, ", lines ", nLines, ", masters (s05) ", famRec["masters"]];
SetDirectory[wd];
If[!FileExistsQ["preferred"], Export["preferred", "", "Text"]];   (* Kira 3.1 aborts if the preferred_masters file is missing *)
Export["jobs.yaml", StringReplace["jobs:
 - reduce_sectors:
    reduce:
     - {sectors: [SEC], r: RR, s: 1}
    select_integrals:
      select_mandatory_recursively:
       - {sectors: [SEC], r: RR, s: 1, d: 2}
    select_masters_reduction:
      - trimBasis
    preferred_masters: preferred
    run_initiate: true
    run_triangular: sectorwise
    run_back_substitution: true
    conditional: true
 - kira2math:
    target:
     - {sectors: [SEC], r: RR, s: 1, d: 2}
", {"SEC" -> ToString[topSectorInt], "RR" -> ToString[nLines + 2]}], "Text"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/findfactorizedbasis/findFactorizedBasis.m"];
(* the package expects {kira executable, "options"} (it uses pathToKira[[1]] and splits pathToKira[[2;;]]) *)
getNewBasis[ToExpression[famName], {s, t, w}, {"/u/home/r/rushil/polarized_sidis_n3lo/.tools/bin/kira", "-i2 jobs.yaml -p" <> Environment["NSLOTS"]}, d, topSectorInt];
np = If[FileExistsQ["preferred"], Length[Select[ReadList["preferred", String], StringContainsQ[#, "["] &]], 0];
pr["TOOL preferred basis: ", np, " entries; GATE basis_size ", If[np === famRec["masters"], "PASS", "FAIL"]];
If[FileExistsQ["preferred"], CopyFile["preferred", FileNameJoin[{out, "preferred_basis.txt"}], OverwriteTarget -> True]];
pr["DONE ffb"];
