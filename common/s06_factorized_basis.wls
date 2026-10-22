(* s06 step 2d: d-factorizing master basis for family rr129 with findFactorizedBasis.m (Usovitsch, arXiv:2002.08173,
   git 12238a2) driving Kira 3.1 at numerical sample points. Job file follows the package documentation
   (top sector, r = 11, s = 1, dots d = 2 so that every candidate replacement master appears).
   Output: file "preferred" in the work directory = new basis, for Kira's preferred_masters. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
src = "/u/scratch/r/rushil/polarized_sidis_n3lo_work/s05_kira/RR/rr129";
wd = "/u/scratch/r/rushil/polarized_sidis_n3lo_work/s06_ffb/rr129";
If[!DirectoryQ[wd], CreateDirectory[FileNameJoin[{wd, "config"}], CreateIntermediateDirectories -> True];
  CopyFile[FileNameJoin[{src, "config", #}], FileNameJoin[{wd, "config", #}]] & /@ {"integralfamilies.yaml", "kinematics.yaml"}];
SetDirectory[wd];
If[!FileExistsQ["preferred"], Export["preferred", "", "Text"]];   (* Kira 3.1 aborts if the preferred_masters file is missing *)
Export["jobs.yaml", "jobs:
 - reduce_sectors:
    reduce:
     - {sectors: [511], r: 11, s: 1}
    select_integrals:
      select_mandatory_recursively:
       - {sectors: [511], r: 11, s: 1, d: 2}
    select_masters_reduction:
      - trimBasis
    preferred_masters: preferred
    run_initiate: true
    run_triangular: sectorwise
    run_back_substitution: true
    conditional: true
 - kira2math:
    target:
     - {sectors: [511], r: 11, s: 1, d: 2}
", "Text"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/findfactorizedbasis/findFactorizedBasis.m"];
(* the package expects {kira executable, "options"} (it uses pathToKira[[1]] and splits pathToKira[[2;;]]) *)
getNewBasis[rr129, {s, t, w}, {"/u/home/r/rushil/polarized_sidis_n3lo/.tools/bin/kira", "-i2 jobs.yaml -p" <> Environment["NSLOTS"]}, d, 511];
pr["TOOL preferred basis: ", If[FileExistsQ["preferred"], Length[ReadList["preferred", String]], "none"], " entries"];
pr["DONE ffb"];
