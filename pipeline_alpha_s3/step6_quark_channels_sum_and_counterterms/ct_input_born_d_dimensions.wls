(* m20_born (2026-12-05): O(alpha_s^3), step 4b input (notes item 138): the Born term gamma*(q) q(p) -> q(k) g(P), P = p + q - k,
   in D dimensions, in the photon projections of the stored integrands (eps1^mu eps2^nu -> g^{mu nu}, p p, k k, (p k + k p)/2, q p),
   spin and polarization sums, without colour, charge, coupling and average factors (one global constant, fixed at the assembly).
   Trace with FeynCalc (two diagrams).  Output nnlo/born.m = <|"G", "PP", "KK", "PK", "QP"|>(s, t, Q2, D) at s23 = 0. *)
PrependTo[$Path, "/u/home/r/rushil/.Mathematica/Applications"];
$FeynCalcStartupMessages = False; Needs["FeynCalc`"];
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
ScalarProduct[p, p] = 0; ScalarProduct[k, k] = 0; ScalarProduct[q, q] = -Q2;
ScalarProduct[p, q] = (Q2 + s)/2; ScalarProduct[p, k] = (Q2 + s + t)/2; ScalarProduct[q, k] = -(Q2 + t)/2;
(* amplitude side: ubar(k) Gam[mu, al] u(p);  conjugate side reversed *)
gam[mu_, al_] := GAD[al] . (GSD[p] + GSD[q]) . GAD[mu]/s + GAD[mu] . (GSD[k] - GSD[q]) . GAD[al]/t;
gamc[nu_, al_] := GAD[nu] . (GSD[p] + GSD[q]) . GAD[al]/s + GAD[al] . (GSD[k] - GSD[q]) . GAD[nu]/t;
W = -DiracTrace[GSD[k] . gam[mu, al] . GSD[p] . gamc[nu, al]] // DotSimplify;
proj[v1_, v2_] := Simplify[Contract[DiracSimplify[W FVD[v1, mu] FVD[v2, nu]]] /. D -> 4 - 2 eps];
res = <|"G" -> Simplify[Contract[DiracSimplify[W MTD[mu, nu]]] /. D -> 4 - 2 eps], "PP" -> proj[p, p], "KK" -> proj[k, k],
   "PK" -> Simplify[(proj[p, k] + proj[k, p])/2], "QP" -> proj[q, p]|>;
Print[InputForm[res]];
If[! FreeQ[res, Pair | DiracTrace | Momentum], Print["trace not evaluated"]; Abort[]];
Put[res, odir <> "born.m"];
