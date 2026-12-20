(* x86_famsum (2026-12-06, item 159): sum of the family integrands of one channel/spin (x84 output pf_raw_<ch>_<spin>/) per family,
   projection and colour monomial.  Colour: every coefficient times the channel normalisation (2N for an initial quark,
   (N^2-1)(D-2) for an initial gluon, i.e. the inverse of the average) is a polynomial in N, 1/N, Nf, cm1, cm2 over a
   colour-free denominator; it is split into monomials so that each reduction has kinematics and d only.
   usage: x86_famsum.wls <ch> <spin>  -> allch_e/fs_<ch>_<spin>/<family>.m = <|lab -> <|monomial -> {{index, coeff}..}|>|>,
   with the normalisation stored in allch_e/fs_<ch>_<spin>/norm.m *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; ch = args[[1]]; sp = args[[2]];
nrm = If[MemberQ[{"gq", "gg"}, ch], (SUNN^2 - 1) (D - 2), 2 SUNN];
(* XX: the spin constants of x81 are rational in the kinematics (x73b, item 154); substituted after the sum *)
bq = (Q2 + s - s23 + t)/(Q2 + s); aq = (-(Q2 + t)/2 + bq Q2)/((Q2 + s)/2);
QE = (Q2^2 + Q2 s - 2 Q2 s23 + Q2 t - s t)/(2 (Q2 + s)); kT2 = (QE^2 - (Q2 + t)^2/4)/Q2;
alU = Together[(-(Q2 + t)/(2 QE))/kT2]; beU = 1/QE;
spinR = If[sp === "XX", {ca -> -alU aq, cb -> bq, cc -> beU - alU bq}, {}];
files = FileNames["d*.m", odir <> "pf_raw_" <> ch <> "_" <> sp];
raw = FileNames["d*.m", odir <> "raw_" <> ch <> "_" <> sp];
Print[ch, " ", sp, ": ", Length[files], " mapped diagrams of ", Length[raw], " raw"];
(* v2 (2026-12-06): v1 spent 436 s reading and ~10^4 s in a serial loop (Select over all keys per family, Append-accumulation,
   Together + colour split per family integral).  Now: Sow/GroupBy once, the per-integral work in parallel subkernels. *)
bad = 0;
pairs = Reap[Do[With[{d = Get[f]}, If[! AssociationQ[d["res"]], bad++,
      KeyValueMap[Function[{fam, r}, Do[Sow[{fam, lab, x[[1]]} -> x[[2]]], {lab, Keys[r]}, {x, r[lab]}]], d["res"]]]], {f, files}]][[2]];
If[bad > 0, Print["FAIL: ", bad, " diagrams without a family map"]; Exit[1]];
acc = GroupBy[If[pairs === {}, {}, First[pairs]], First -> Last]; Clear[pairs];
Print["family integrals (with projection): ", Length[acc], "  [", Round[AbsoluteTime[] - t0], " s]"];
cvars = {SUNN, Nf, cm1, cm2};
(* coefficient -> {colour exponents -> coefficient}; "ERR" if colour sits in a denominator *)
split[c_] := Catch[Module[{x = Together[nrm c], n, dd, cr},
   n = Numerator[x]; dd = Denominator[x];
   (* move powers of N from the denominator *)
   With[{k = Exponent[dd, SUNN]}, If[k > 0, If[! PolynomialQ[dd/SUNN^k, SUNN] || ! FreeQ[Together[dd/SUNN^k], SUNN], Throw[{"ERR", dd}, "sp"]];
      dd = Together[dd/SUNN^k]; n = n SUNN^-k]];
   If[! FreeQ[dd, SUNN | Nf | cm1 | cm2], Throw[{"ERR", dd}, "sp"]];
   cr = CoefficientRules[Expand[n SUNN^8], cvars];
   (#[[1]] - {8, 0, 0, 0}) -> Together[#[[2]]/dd] & /@ cr], "sp"];
work[{k_, vs_}] := With[{c = Together[Together[Total[vs]] /. spinR]}, If[c === 0, Nothing, {k, split[c]}]];
nk = ToExpression[Environment["SLURM_CPUS_PER_TASK"] /. $Failed -> "1"];
If[nk > 1, LaunchKernels[nk]; DistributeDefinitions[split, work, nrm, spinR, cvars]];
done = If[nk > 1, ParallelMap[work, KeyValueMap[List, acc], Method -> "ItemsPerEvaluation" -> 500], work /@ KeyValueMap[List, acc]];
Clear[acc];
errs = Select[done, MatchQ[#[[2]], {"ERR", _}] &];
If[errs =!= {}, Print["colour in a denominator: ", InputForm[errs[[1, 2, 2]]]]; Exit[1]];
Print["sums and colour split: ", Length[done], " non-zero  [", Round[AbsoluteTime[] - t0], " s]"];
out = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> (Environment["X86_OUTSUF"] /. $Failed -> "") <> "/"; If[! DirectoryQ[out], CreateDirectory[out, CreateIntermediateDirectories -> True]];
KeyValueMap[Function[{fam, its}, Module[{res},
    res = Association[KeyValueMap[Function[{lab, its2}, lab -> GroupBy[Flatten[Function[it, ({#[[1]], {it[[1, 3]], #[[2]]}} & /@ it[[2]])] /@ its2, 1], First -> Last]],
       GroupBy[its, #[[1, 2]] &]]];
    Put[res, out <> fam <> ".m"];
    Print["  ", fam, ": ", Total[Length /@ Flatten[Values /@ Values[res], 1]], " entries, monomials ", Union @@ (Keys /@ Values[res])]]],
  GroupBy[done, #[[1, 1]] &]];
Put[<|"norm" -> nrm, "vars" -> cvars|>, out <> "norm.m"];
Print["done  [", Round[AbsoluteTime[] - t0], " s]"];
