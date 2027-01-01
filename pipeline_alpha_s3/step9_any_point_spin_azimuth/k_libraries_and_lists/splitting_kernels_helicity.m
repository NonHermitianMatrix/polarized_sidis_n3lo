(* splitting_kernels_helicity.m: Splitting kernels, helicity. *)
(* splitting_kernels_helicity.m (2026-12-23, notes 245(i), class 3): evolution kernels of the helicity (longitudinally polarized) densities and
   fragmentation functions, regular parts at x < 1, a_s = alpha_s/(4 pi), per flavour, labels "final<-initial" as splitting_kernels.m.
   To be loaded after splitting_kernels_with_gluon_nlo.m (uses kCF, kCA, knf, kb0, P1Sp, P1Sm).
   Scheme: BMHV gamma5 with the helicity restoration at first order, Z = 1 + a_s z1, z1 = -8 CF (1-x) on every quark and antiquark
   line (hep-ph/9512218 eq. (23), z_qq = -CF (1-x) for alpha_s/(2 pi); hep-ph/9612250 eqs. (46), (47) for the time-like case), and no
   second-order term in Z.  Transition functions Gamma = Z Gamma(HV), hence (notes):
     Gamma_1 = -(1/eps) K0,   K0 = DeltaP0 - eps z1   (the term 4 eps (1-x) in the entry u<-u below; ktH),
     Gamma_2 = (K0 K0 + b0 K0)/(2 eps^2) - DeltaP1/(2 eps) - z1 z1/2   with the conventional MSbar DeltaP1 of the literature,
   and the finite term -z1 z1/2 is carried as + eps zzH in the NLO entry u<-u (the counterterm has -(1/(2 eps)) P1 (x) omega_1).
   Sources (read from literature/):
     LO: hep-ph/9612250 eq. (losplit).
     NLO space-like: Vogelsang hep-ph/9512218 eqs. (26)-(30) (final MSbar results; alpha_s/(2 pi), hence the factor 4; T_R N_f = nf/2):
       non-singlet DeltaP(+-) = P(-+) of the unpolarized case, so u<-u = (P+ + P-)/2 + ps/(2 nf), ub<-u = (P- - P+)/2 + ps/(2 nf).
     NLO time-like: Stratmann-Vogelsang hep-ph/9612250 eqs. (deldef), (polfin): DeltaP(T) = DeltaP(S) + Delta_ij; in their time-like
       matrix (singmat) Delta P_gq(T) is the transition quark -> gluon (our g<-u) and Delta P_qg(T)/(2 nf) gluon -> quark (our u<-g).
   Transcription checks (python, scratchpad kern_check.py, kern_check2.py): first moment of DeltaP_qg(1) = 0 per colour factor;
   first moment of DeltaP_gg(1) with its endpoint terms = 17/6 CA^2 - CF TR Nf - 5/3 CA TR Nf; second and third moments of all
   Delta_ij against the appendix of hep-ph/9612250.  DeltaP_gq(1) (eq. (29)) is tested by the single pole of the counterterm. *)
IxH[x_] := -2 PolyLog[2, -x] - 2 Log[x] Log[1 + x] + Log[x]^2/2 - Zeta[2];
S1H[z_] := -PolyLog[2, 1 - z];
(* LO: entries {coefficient, regular part, coefficient of [1/(1-x)]_+, coefficient of delta(1-x)} as the table kt of counterterm_one_loop_part_gluon_channels *)
ktH = <|"u<-u" -> {{2 kCF, Function[x, -1 - x + 4 eps (1 - x)], 2, 3/2}}, "g<-u" -> {{2 kCF, Function[x, 2 - x], 0, 0}},
   "u<-g" -> {{1, Function[x, 2 x - 1], 0, 0}}, "g<-g" -> {{4 kCA, Function[x, 1 - 2 x], 1, 0}, {kb0, Function[x, 0], 0, 1}}|>;
zzH[x_] := 64 kCF^2 (-(1 + x) Log[x] - 2 (1 - x));     (* z1 (x) z1 *)
(* NLO space-like *)
dP1Sps[x_] := 4 kCF knf ((1 - x) - (1 - 3 x) Log[x] - (1 + x) Log[x]^2);
dP1Sqg[x_] := With[{L1 = Log[1 - x], L0 = Log[x], z2 = Zeta[2], tr = knf/2, p = 2 x - 1, pm = -2 x - 1},
   4 (kCF tr (-22 + 27 x - 9 L0 + 8 (1 - x) L1 + p/2 (4 L1^2 - 8 L1 L0 + 2 L0^2 - 8 z2))
      + kCA tr (2 (12 - 11 x) - 8 (1 - x) L1 + 2 (1 + 8 x) L0 - 2 (L1^2 - z2) p - (2 IxH[x] - 3 L0^2) pm))];
dP1Sgq[x_] := With[{L1 = Log[1 - x], L0 = Log[x], z2 = Zeta[2], tr = knf/2, p = 2 - x, pm = 2 + x},
   4 (kCF tr (-4/9 (x + 4) - 4/3 p L1)
      + kCF^2 (-1/2 - (4 - x) L0/2 - pm L1 + (-4 - L1^2 + L0^2/2) p)
      + kCA kCF ((4 - 13 x) L0 + (10 + x) L1/3 + (41 + 35 x)/9 + (-2 IxH[x] + 3 L0^2) pm/2 + (L1^2 - 2 L1 L0 - z2) p))];
dP1Sgg[x_] := With[{L1 = Log[1 - x], L0 = Log[x], z2 = Zeta[2], tr = knf/2, p = 1/(1 - x) - 2 x + 1, pm = 1/(1 + x) + 2 x + 1},
   4 (-kCA tr (4 (1 - x) + 4/3 (1 + x) L0 + 20/9 p) - kCF tr (10 (1 - x) + 2 (5 - x) L0 + 2 (1 + x) L0^2)
      + kCA^2 ((29 - 67 x) L0/3 - 19/2 (1 - x) + 4 (1 + x) L0^2 - 2 IxH[x] pm + (67/9 - 4 L1 L0 + L0^2 - 2 z2) p))];
dP1S["u<-u"][x_] := (P1Sp[x] + P1Sm[x])/2 + dP1Sps[x]/(2 knf) + eps zzH[x];
dP1S["ub<-u"][x_] := (P1Sm[x] - P1Sp[x])/2 + dP1Sps[x]/(2 knf);
dP1S["ps"][x_] := dP1Sps[x]/(2 knf);
dP1S["u<-g"][x_] := dP1Sqg[x]/(2 knf);
dP1S["g<-u"][x_] := dP1Sgq[x];
dP1S["g<-g"][x_] := dP1Sgg[x];
(* NLO time-like: differences to the space-like kernels *)
dDqq[z_] := 4 kCF^2 Log[z]/(1 - z) (4 (1 + z^2) Log[1 - z] - (1 + 3 z^2) Log[z] + z^2 + 4 z + 1);
dDps[z_] := 16 kCF (knf/2) (Log[z] - 3) ((1 + z) Log[z] + 2 (1 - z));
dDgq[z_] := With[{L1 = Log[1 - z], L0 = Log[z], tf = knf/2},
   4 (kCF^2/3 ((2 - z) (-24 S1H[z] - 4 Pi^2 + 6 L1^2 + 12 L1 L0 - 3 L0^2 + 15 L0) + (15 z - 6) L1 - 33 z + 54)
      + kCA kCF/9 (6 (2 - z) (12 S1H[z] + 2 Pi^2 - 3 L1^2) + (6 - 39 z) L1 - 18 (z + 4) L0^2 + 72 (3 z - 1) L0 - 71 z + 4)
      + 4/9 kCF tf (3 (2 - z) L1 + z + 4))];
dDqg[z_] := With[{L1 = Log[1 - z], L0 = Log[z], tf = knf/2},
   4 (8/9 tf^2 (-3 (2 z - 1) (L1 + L0) - 4 z - 1)
      + 2/3 kCF tf ((2 z - 1) (24 S1H[z] + 4 Pi^2 - 6 L1^2 - 3 L0^2) + (6 z - 15) L1 + 30 L0 - 78 z + 57)
      + 2/9 kCA tf (6 (2 z - 1) (-12 S1H[z] - 2 Pi^2 + 6 L1 L0 + 3 L1^2) - (6 z - 39) L1 + 36 (1 + z) L0^2 - 3 (26 z + 11) L0 + 284 z - 217))];
dDgg[z_] := With[{L1 = Log[1 - z], L0 = Log[z], tf = knf/2},
   4 (4 kCF tf (6 (1 - z) + 6 L0 + (1 + z) L0^2) - 8/3 kCA tf (2 z^2 - 3 z + 2)/(1 - z) L0
      + 2/3 kCA^2 L0/(1 - z) (12 (2 z^2 - 3 z + 2) L1 + 6 (3 z - 4) L0 - 26 z^2 + 63 z - 26))];
dP1T["u<-u"][z_] := dP1S["u<-u"][z] + dDqq[z] + dDps[z]/(2 knf);
dP1T["ub<-u"][z_] := dP1S["ub<-u"][z] + dDps[z]/(2 knf);
dP1T["ps"][z_] := (dP1Sps[z] + dDps[z])/(2 knf);
dP1T["u<-g"][z_] := (dP1Sqg[z] + dDqg[z])/(2 knf);
dP1T["g<-u"][z_] := dP1Sgq[z] + dDgq[z];
dP1T["g<-g"][z_] := dP1Sgg[z] + dDgg[z];
