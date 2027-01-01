(* splitting_kernels_linear_gluon.m: Splitting kernels, linearly polarized gluon. *)
(* splitting_kernels_linear_gluon.m (2026-12-23, notes 245(i), class 4): evolution kernels of the linearly polarized gluon (no mixing with quarks or with the
   unpolarized gluon), regular parts at x < 1, a_s = alpha_s/(4 pi), to be loaded after splitting_kernels_with_gluon_nlo.m.
   LO (Artru-Mekhfi; Vogelsang hep-ph/9805295 text after eq. (pgglnlo)): P0 = 4 CA [x/(1-x)]_+ + b0 delta(1-x)
       = 4 CA (-1 + [1/(1-x)]_+) + b0 delta(1-x); no eps terms at x < 1 in d dimensions (same source, Sec. 4).
   NLO space-like: Vogelsang hep-ph/9805295 eq. (pgglnlo) (literature/vogelsang_9805295/wvcracow.tex), given for alpha_s/(2 pi),
       hence the factor 4; T_f = nf/2; S_2(x) = H_00 - 2 H_(-1,0) - zeta_2.
   NLO time-like: NOT in the literature I have; taken as space-like + 2 [ln x P0] (x) P0 (the relation of the non-singlet and transversity
       kernels, splitting_kernels.m header, SV hep-ph/0108241 eq. (18)), which for P0 = 2 CA p_+ + b0 delta, p = 2x/(1-x), is
       4 CA ln x p (b0 + CA (4 ln(1-x) - 2 ln x)).  It is tested by the single pole of the outgoing-gluon blocks. *)
P1SL[x_] := Module[{h = hp[x], z2 = Zeta[2], p = 2 x/(1 - x), pm = -2 x/(1 + x), tf = knf/2},
   4 (kCA^2 ((67/18 - z2 + h["00"] + 2 h["10"] + 2 h["2"]) p + (1 - x^3)/(6 x) + (h["00"] - 2 h["m10"] - z2) pm)
      + kCA tf (-10/9 p + (1 - x^3)/(3 x)) - kCF tf 2 (1 - x^3)/(3 x))];
dPL[x_] := With[{p = 2 x/(1 - x)}, 4 kCA Log[x] p (kb0 + kCA (4 Log[1 - x] - 2 Log[x]))];
P1TL[x_] := P1SL[x] + dPL[x];
P1S["gL<-gL"][x_] := P1SL[x];
