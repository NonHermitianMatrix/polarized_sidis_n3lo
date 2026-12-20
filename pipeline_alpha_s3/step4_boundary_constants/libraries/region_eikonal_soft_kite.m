(* region_eikonal_soft_kite.m (2026-12-08, notes item 200) = x111_eikspec2 (loaded before) + lambda = -4 type N4, the soft kite (x111h_eikrec.py).
   Soft l1, l2, K = l1 + l2: (-K^2)^-1, (-l1^2)^-q1, (-l2^2)^-q2, and on each side one eikonal and one Delta-line (unit):
     (-2 v1.l1)(-s - 2 v4.l1)(-s - 2 v5.l2)(-2 v6.l2),  v5 = -v4 (along X).   A = 2 v1.v4, B = 2 v5.v6, C = -2 v1.v6.
   Schwinger, Gaussian exponent -[x2 J1^2 + x1 J2^2 + x9 (J1 - J2)^2]/U, J1 = a1 v1 + a4 v4, J2 = a5 v5 + a6 v6; a4, a5 exact; the
   projective scale; the w-integrals after one Feynman parameter; one MB pair closed by Barnes-type steps (notes item 200):
     q = {1,1}:  Gamma(1+2eps) Gamma(2+4eps) Gamma(-2eps)^2 J2(eps) (A-i0)^(2eps) (B-i0)^(2eps) (C-i0)^(-1-2eps) (-s-i0)^(-2-4eps),
                 J2 = Int_0^1 du u^eps (1-u)^(3eps) [Int_u^1 dt (t(1-t))^(-1-eps)]^2  (series from soft_kite_function_J2.wls, allch_e/n4_J2.m);
     q = {0,1} or {1,0}:  Gamma(2eps) Gamma(4eps) Gamma(1-2eps) Gamma(1-eps) Gamma(-eps)/eps (A-i0)^(-1+2eps) (B-i0)^(-1+2eps) (C-i0)^(-2eps) (-s-i0)^(-4eps)
                 (equal to the iterated one-loop route: inner bubble-free one-loop monomial, then Jform; checked by hand).
   Caveat: J2 enters as a truncated series (orders -2..NJ); rows need nrm pre through eps^Kx, i.e. J2 through eps^(Kx+1). *)
n4dat = If[FileExistsQ[odir <> "allch_e/n4_J2.m"], Get[odir <> "allch_e/n4_J2.m"], <|"NJ" -> None, "c" -> {}|>];
n4J2 = Total[#[[2]] eps^#[[1]] & /@ n4dat["c"]];
Print["x166_eikspec3: N4 loaded, J2 through eps^", n4dat["NJ"], " (rows need eps^(K + shift + 1))"];
DownValues[eikTermN4] = DownValues[eikTerm] /. eikTerm -> eikTermN4; Clear[eikTerm];
eikTerm[rec_] := If[rec["type"] =!= "N4", eikTermN4[rec],
   If[rec["aq"] === {1, 1} && n4dat["NJ"] === None, AppendTo[eikWhy, "N4: allch_e/n4_J2.m missing"]; None,
   Module[{hard = Times @@ (#[[1]]^-#[[2]] & /@ rec["hard"]), A = rec["A"], B = rec["B"], Cc = rec["C"]},
    If[rec["aq"] === {1, 1},
     {-2 - 4 eps, {rec["sign"] hard Gamma[1 + 2 eps] Gamma[2 + 4 eps] Gamma[-2 eps]^2 n4J2 pw[A, 2 eps] pw[B, 2 eps] pw[Cc, -1 - 2 eps], None}},
     {-4 eps, {rec["sign"] hard Gamma[2 eps] Gamma[4 eps] Gamma[1 - 2 eps] Gamma[1 - eps] Gamma[-eps]/eps pw[A, -1 + 2 eps] pw[B, -1 + 2 eps] pw[Cc, -2 eps], None}}]]]];
