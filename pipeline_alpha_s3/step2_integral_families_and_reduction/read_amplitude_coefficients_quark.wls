(* x89_Kfam (2026-12-06, item 159): kf/<fam>/K_amp.txt (Ratracer) -> Kfam/<fam>.m = <|"Masters" -> {...}, "K" -> <|{ch_spin, lab, colour
   exponents {N, Nf, cm1, cm2}} -> {coefficients of the masters}|>|>, d -> 4 - 2 eps, Q2 = 1, normalisation of x86 (norm.m).
   With second argument "der" (item 161): kf/<fam>/K_der.txt (x90 + run_ratracer_amplitude_reduction_quark.sh der) -> Kfam/<fam>_B.m = <|"Masters", "B"|>,
   d/ds23 M = B M; FAIL if a derivative needs an integral outside the masters of Kfam/<fam>.m (seeds too small, item 159(b)). *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; k = odir <> "kf/" <> fam <> "/";
der = Length[args] >= 2 && args[[2]] === "der";
suf = Environment["RAT_SUF"] /. $Failed -> "";   (* slice runs (item 163): K_amp_sl.txt -> Kfam/<fam>_sl.m etc. *)
If[! der,
  amap = Get[k <> "amp_map.m"];
  ToExpression[Import[k <> "K_amp" <> suf <> ".txt", "Text"]];
  (* AMP[i] (old files) or AMP[h,t,u] (decimal digits, x88 since 2026-12-06) *)
  dv = Cases[DownValues[CO], HoldPattern[Verbatim[HoldPattern][CO[AMP[p__Integer], m_]] :> v_] :> {FromDigits[{p}], m, v}];
  masters = Union[dv[[All, 2]]];
  pos = Association[Thread[masters -> Range[Length[masters]]]];
  KA = Association[Table[amap[[p]] -> Module[{v = ConstantArray[0, Length[masters]]},
        Do[If[x[[1]] == p, v[[pos[x[[2]]]]] = Together[x[[3]] /. d -> 4 - 2 eps]], {x, dv}]; v], {p, Length[amap]}]];
  If[! DirectoryQ[odir <> "Kfam"], CreateDirectory[odir <> "Kfam"]];
  Put[<|"Masters" -> masters, "K" -> KA|>, odir <> "Kfam/" <> fam <> suf <> ".m"];
  Print[fam, ": masters ", Length[masters], ", AMP ", Length[amap], ", coefficients ", Length[dv], ", sectors of the masters ",
    Sort[Tally[Count[List @@ #, _?Positive] & /@ masters]]],
  (* der *)
  masters = Get[odir <> "Kfam/" <> fam <> suf <> ".m"]["Masters"]; dmap = Get[k <> "der_map.m"];
  If[(List @@@ masters) =!= dmap, Print["FAIL: der_map differs from the masters"]; Exit[1]];
  ToExpression[Import[k <> "K_der" <> suf <> ".txt", "Text"]];
  dv = Cases[DownValues[CO], HoldPattern[Verbatim[HoldPattern][CO[DER[p__Integer], m_]] :> v_] :> {FromDigits[{p}], m, v}];
  extra = Complement[Union[dv[[All, 2]]], masters];
  If[extra =!= {}, Print["FAIL: derivatives need integrals outside the masters (seeds too small): ", Length[extra], " ", InputForm[Take[extra, UpTo[5]]]]; Exit[1]];
  pos = Association[Thread[masters -> Range[Length[masters]]]];
  B = ConstantArray[0, {Length[masters], Length[masters]}];
  Do[B[[x[[1]], pos[x[[2]]]]] = Together[x[[3]] /. d -> 4 - 2 eps], {x, dv}];
  Put[<|"Masters" -> masters, "B" -> B|>, odir <> "Kfam/" <> fam <> suf <> "_B.m"];
  Print[fam, ": B ", Dimensions[B], ", non-zero ", Count[Flatten[B], x_ /; x =!= 0]]];
