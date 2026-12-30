(* y11_famsum (2026-12-23, notes 245(i)) = x86_famsum for a spin block whose insertion is polynomial in spin constants (XX: ca, cb, cc of
   x81): the constants are NOT substituted; they are split off like the colour factors (monomial key = exponents of SUNN, Nf, cm1, cm2,
   ca, cb, cc), so the coefficients stay as small as in UU.  The numbers ca, cb, cc are inserted at the point in the assembly (y11_assemble).
   Output allch_e/fs_<ch>_<spin>_sm/.  Former header follows. *)
(* x86_famsum (2026-12-06, item 159): sum of the family integrands of one channel/spin (x84 output pf_raw_<ch>_<spin>/) per family,
   projection and colour monomial.  Colour: every coefficient times the channel normalisation (2N for an initial quark,
   (N^2-1)(D-2) for an initial gluon, i.e. the inverse of the average) is a polynomial in N, 1/N, Nf, cm1, cm2 over a
   colour-free denominator; it is split into monomials so that each reduction has kinematics and d only.
   usage: x86_famsum.wls <ch> <spin> [w nw]   part w of nw  -> allch_e/fs_<ch>_<spin>/part_<w>.m
          x86_famsum.wls <ch> <spin> merge nw               -> allch_e/fs_<ch>_<spin>/<family>.m = <|lab -> <|monomial -> {{index, coeff}..}|>|>,
   with the normalisation stored in allch_e/fs_<ch>_<spin>/norm.m.  Without [w nw]: everything in one process (= nw 1 + merge).
   v1: 436 s reading, ~10^4 s serial loop.  v2: ParallelMap over subkernels stalled: the 472k keys (12 GB) must be serialised
   through MathLink before any subkernel starts (16 idle subkernels after 25 min).  v3: no data transfer at all; part w keeps
   only the keys with CRC32(key) mod nw = w-1, reads the files itself, sums and splits them; one merge writes the families. *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; ch = args[[1]]; sp = args[[2]];
mode = Which[Length[args] < 4, "all", args[[3]] === "merge", "merge", True, "part"];
nw = If[mode === "all", 1, ToExpression[args[[4]]]]; w = If[mode === "part", ToExpression[args[[3]]], 1];
out = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> "_sm/";
If[! DirectoryQ[out], CreateDirectory[out, CreateIntermediateDirectories -> True]];
nrm = If[MemberQ[{"gq", "gg"}, ch], (SUNN^2 - 1) (D - 2), 2 SUNN];
cvars = {SUNN, Nf, cm1, cm2, ca, cb, cc};
If[mode =!= "merge",
  (* XX: the spin constants of x81 are rational in the kinematics (x73b, item 154); substituted after the sum *)
  bq = (Q2 + s - s23 + t)/(Q2 + s); aq = (-(Q2 + t)/2 + bq Q2)/((Q2 + s)/2);
  QE = (Q2^2 + Q2 s - 2 Q2 s23 + Q2 t - s t)/(2 (Q2 + s)); kT2 = (QE^2 - (Q2 + t)^2/4)/Q2;
  alU = Together[(-(Q2 + t)/(2 QE))/kT2]; beU = 1/QE;
  spinR = {};
  files = FileNames["d*.m", odir <> "pf_raw_" <> ch <> "_" <> sp];
  raw = FileNames["d*.m", odir <> "raw_" <> ch <> "_" <> sp];
  Print[ch, " ", sp, ": ", Length[files], " mapped diagrams of ", Length[raw], " raw; part ", w, " of ", nw];
  mine[k_] := nw == 1 || Mod[Hash[ToString[k, InputForm], "CRC32"], nw] == w - 1;
  bad = 0;
  pairs = Reap[Do[With[{d = Get[f]}, If[! AssociationQ[d["res"]], bad++,
        KeyValueMap[Function[{fam, r}, Do[With[{k = {fam, lab, x[[1]]}}, If[mine[k], Sow[k -> x[[2]]]]], {lab, Keys[r]}, {x, r[lab]}]], d["res"]]]], {f, files}]][[2]];
  If[bad > 0, Print["FAIL: ", bad, " diagrams without a family map"]; Exit[1]];
  acc = GroupBy[If[pairs === {}, {}, First[pairs]], First -> Last]; Clear[pairs];
  Print["family integrals (with projection) in this part: ", Length[acc], "  [", Round[AbsoluteTime[] - t0], " s]"];
  (* coefficient -> {colour exponents -> coefficient}; "ERR" if colour sits in a denominator *)
  split[c_] := Catch[Module[{x = Together[nrm c], n, dd, cr},
     n = Numerator[x]; dd = Denominator[x];
     (* move powers of N from the denominator *)
     With[{k = Exponent[dd, SUNN]}, If[k > 0, If[! PolynomialQ[dd/SUNN^k, SUNN] || ! FreeQ[Together[dd/SUNN^k], SUNN], Throw[{"ERR", dd}, "sp"]];
        dd = Together[dd/SUNN^k]; n = n SUNN^-k]];
     If[! FreeQ[dd, SUNN | Nf | cm1 | cm2], Throw[{"ERR", dd}, "sp"]];
     cr = CoefficientRules[Expand[n SUNN^8], cvars];
     (#[[1]] - PadRight[{8}, Length[cvars]]) -> Together[#[[2]]/dd] & /@ cr], "sp"];
  work[{k_, vs_}] := With[{c = Together[Together[Total[vs]] /. spinR]}, If[c === 0, Nothing, {k, split[c]}]];
  done = work /@ KeyValueMap[List, acc]; Clear[acc];
  errs = Select[done, MatchQ[#[[2]], {"ERR", _}] &];
  If[errs =!= {}, Print["colour in a denominator: ", InputForm[errs[[1, 2, 2]]]]; Exit[1]];
  Print["sums and colour split: ", Length[done], " non-zero  [", Round[AbsoluteTime[] - t0], " s]"];
  If[mode === "part", Put[done, out <> "part_" <> ToString[w] <> ".m"]; Print["part written  [", Round[AbsoluteTime[] - t0], " s]"]; Exit[0]]];
If[mode === "merge",
  parts = Table[out <> "part_" <> ToString[i] <> ".m", {i, nw}];
  If[! AllTrue[parts, FileExistsQ], Print["FAIL: missing parts ", Select[parts, ! FileExistsQ[#] &]]; Exit[1]];
  done = Join @@ (Get /@ parts);
  Print["merge: ", Length[done], " non-zero family integrals from ", nw, " parts  [", Round[AbsoluteTime[] - t0], " s]"]];
KeyValueMap[Function[{fam, its}, Module[{res},
    res = Association[KeyValueMap[Function[{lab, its2}, lab -> GroupBy[Flatten[Function[it, ({#[[1]], {it[[1, 3]], #[[2]]}} & /@ it[[2]])] /@ its2, 1], First -> Last]],
       GroupBy[its, #[[1, 2]] &]]];
    Put[res, out <> fam <> ".m"];
    Print["  ", fam, ": ", Total[Length /@ Flatten[Values /@ Values[res], 1]], " entries, monomials ", Union @@ (Keys /@ Values[res])]]],
  GroupBy[done, #[[1, 1]] &]];
Put[<|"norm" -> nrm, "vars" -> cvars|>, out <> "norm.m"];
If[mode === "merge", DeleteFile /@ parts];
Print["done  [", Round[AbsoluteTime[] - t0], " s]"];
