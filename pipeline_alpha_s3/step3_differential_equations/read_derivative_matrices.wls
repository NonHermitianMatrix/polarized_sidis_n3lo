(* x168b_Bvar (2026-12-09, notes item 206): kf/<fam>/K_<tag>.txt (run_ratracer_derivative_equations.sh) -> Kfam/<fam>_<tag>.m = <|"Masters", "B", "var"|>,
   d/dvar M = B M with B rational in the variables left symbolic and eps; FAIL if a derivative needs an integral outside the masters.
   usage: read_derivative_matrices.wls <fam> <var> <tag> *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; k = odir <> "kf/" <> fam <> "/";
masters = Get[odir <> "Kfam/" <> fam <> "_sl.m"]["Masters"];
ToExpression[Import[k <> "K_" <> args[[3]] <> ".txt", "Text"]];
dv = Cases[DownValues[CO], HoldPattern[Verbatim[HoldPattern][CO[DER[p__Integer], m_]] :> v_] :> {FromDigits[{p}], m, v}];
extra = Complement[Union[dv[[All, 2]]], masters];
If[extra =!= {}, Print["FAIL: derivatives need integrals outside the masters: ", Length[extra], " ", InputForm[extra]]; Exit[1]];
pos = Association[Thread[masters -> Range[Length[masters]]]];
B = ConstantArray[0, {Length[masters], Length[masters]}];
Do[B[[x[[1]], pos[x[[2]]]]] = x[[3]] /. d -> 4 - 2 eps, {x, dv}];
Put[<|"Masters" -> masters, "B" -> B, "var" -> args[[2]]|>, odir <> "Kfam/" <> fam <> "_" <> args[[3]] <> ".m"];
Print[fam, " ", args[[3]], ": B ", Dimensions[B], ", non-zero ", Count[Flatten[B], x_ /; x =!= 0], "; symbols ", Union[Cases[B, _Symbol, Infinity]],
  "; leaves ", LeafCount[B]];
