(* x152b_blk4 (2026-12-08, notes item 194): step-4 frame of a failed diagonal block, built on the RAW IBP block A = Bs[[ii, ii]].
   The flag frame K of blkgen/flagexp is singular at s23 = 0 (F145: det K ~ s23) and turns the Fuchsian raw block into one with 1/s23^2
   (F25, F84, F145 x120: pole order 2).  Step 4 needs only a frame Fuchsian at 0 with eps^0 residue nilpotent (no resonance in Lee's pair steps,
   exponents lam eps in x110g), not the eps-form, so:
   (1) if A has 1/s23^2 in rows R whose columns have at most a simple pole: shearing J_R = J~_R/s23;
   (2) while the residue has an eigenvalue k + O(eps) with integer k != 0: balance by its spectral projector P (exact in eps),
       (1 - P) + s23 P (k > 0) or (1 - P) + P/s23 (k < 0), which shifts that eigenvalue by -1 / +1 and keeps the block Fuchsian.
   Checks: pole order 1, R_0 nilpotent, eigenvalues lam eps, semisimple.  Output Kfam/<fam><suf>_flag4_<idx>.m (x152_gframe.wls).
   usage: frame_for_failed_block.wls <fam> <suf> "i1,i2,..." *)
$HistoryLength = 0; t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; suf = args[[2]]; ii = ToExpression["{" <> args[[3]] <> "}"];
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
A = Together[Get[odir <> "Kfam/" <> fam <> suf <> "_b0.m"]["Bs"][[ii, ii]]]; n = Length[ii];
pord[x_] := If[x === 0, -Infinity, With[{t = Factor[x]}, Exponent[Denominator[t], s23, Min] - Exponent[Numerator[t], s23, Min]]];
gauge[M_, T_] := Together[Inverse[T] . (M . T - D[T, s23])];
res0[M_] := Together[(s23 M) /. s23 -> 0];
po = Max[pord /@ Flatten[A]]; rows = Select[Range[n], Max[pord /@ A[[#]]] >= 2 &];
stamp[fam, " block ", ii, ": raw pole order at 0 ", po, "; rows with 1/s23^2 ", rows];
T = IdentityMatrix[n];
If[po >= 2, If[AnyTrue[rows, Max[pord /@ A[[All, #]]] > 1 &], Print["not of the shearing type"]; Exit[2]];
  T = DiagonalMatrix[Table[If[MemberQ[rows, i], 1/s23, 1], {i, n}]]];
B = gauge[A, T]; If[Max[pord /@ Flatten[B]] > 1, Print["not Fuchsian after the shearing"]; Exit[2]];
Do[Module[{R = res0[B], ev, bad, lam, k, U, W, Pj},
   ev = Factor[Eigenvalues[R]]; bad = Select[Union[ev], (# /. eps -> 0) =!= 0 &];
   stamp["residue eigenvalues ", InputForm[Tally[ev]]];
   If[bad === {}, Break[]];
   lam = First[bad]; k = lam /. eps -> 0;
   If[! IntegerQ[k], Print["non-integer eps^0 eigenvalue ", k]; Exit[2]];
   U = NullSpace[R - lam IdentityMatrix[n]]; W = NullSpace[Transpose[R] - lam IdentityMatrix[n]];
   If[Length[U] =!= Count[ev, lam] || Length[W] =!= Length[U], Print["eigenvalue ", lam, " not semisimple"]; Exit[2]];
   Pj = Together[Transpose[U] . Inverse[W . Transpose[U]] . W];
   T = Together[T . (IdentityMatrix[n] - Pj + If[k > 0, s23, 1/s23] Pj)]; B = gauge[A, T];
   If[Max[pord /@ Flatten[B]] > 1, Print["balance broke Fuchsianity"]; Exit[2]]], {it, 12}];
R2 = res0[B]; R20 = R2 /. eps -> 0; ev2 = Factor[Eigenvalues[R2]];
nil = Union[Flatten[MatrixPower[R20, n]]] === {0};
ss = Union[Flatten[Together[Fold[Dot, IdentityMatrix[n], (R2 - # IdentityMatrix[n]) & /@ Union[ev2]]]]] === {0};
stamp["frame: pole order at 0 ", Max[pord /@ Flatten[B]], "; residue eigenvalues ", InputForm[Tally[ev2]], "; R_0 nilpotent ", nil, "; semisimple ", ss];
If[! nil || ! AllTrue[ev2, (# /. eps -> 0) === 0 &], Print["frame check failed"]; Exit[3]];
If[! ss, Print["note: residue not semisimple (Jordan block in the block residue)"]];
Put[<|"idx" -> ii, "type" -> "flag", "T" -> T, "Rc" -> ConstantArray[1, n], "shear" -> rows|>, odir <> "Kfam/" <> fam <> suf <> "_flag4_" <> StringRiffle[ToString /@ ii, "_"] <> ".m"];
stamp["written"];
