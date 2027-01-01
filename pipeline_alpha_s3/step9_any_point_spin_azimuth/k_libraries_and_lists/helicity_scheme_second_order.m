(* helicity_scheme_second_order.m: Second-order scheme change from the HVBM to the standard MSbar scheme. *)
(* helicity_scheme_second_order.m (2026-12-28): second-order helicity scheme term, a_s = alphaS/(4 Pi), regular at x < 1, per flavour, labels "final<-initial".
   f(MSbar) = Z (x) f(HV or Larin),  Z = 1 + a_s z1 + a_s^2 z2,  z1 = -8 CF (1-x) on every quark line.
   Space-like: Matiounine, Smith, van Neerven hep-ph/9803439, as printed in arXiv:2510.00100 (appendix, flavour basis; alphaS/(2 Pi) there, hence the factor 4).
   Time-like: arXiv:2509.01655 (ancillary z5TL.m, and z2T(z) = -z z2(1/z) + b0 z1(z) ln z for +-, without the b0 term for ps).
   Our transition functions are Gamma = (1 + a_s z1) Gamma(HV); the full ones have in addition Gamma_2 -> Gamma_2 + z2, i.e. P1 -> P1 - 2 eps z2 in the
   counterterm, so CT_1 -> CT_1 + z2 (x) omega_1 at order eps^0.  Load after splitting_kernels_with_gluon_nlo.m (kCF, kCA, knf). *)
z2pS[x_] := With[{L = Log[x], M = Log[1 + x], N1 = Log[1 - x], d = PolyLog[2, -x], z = Zeta[2]},
   kCF knf (40/9 (1 - x) + 8/3 (1 - x) L) + kCF kCA (-844/9 (1 - x) - 4/3 (29 + 7 x) L + 16 (1 + x) (L M + d) - 8 L^2 + 16 z)
    + kCF^2 (40 (1 - x) + 8 (1 + 2 x) L + 16 (1 - x) N1 L - 32 (1 + x) (L M + d) + 8 (1 + x) L^2 - 16 (1 + x) z)];
z2mS[x_] := With[{L = Log[x], M = Log[1 + x], N1 = Log[1 - x], d = PolyLog[2, -x], z = Zeta[2]},
   kCF knf (40/9 (1 - x) + 8/3 (1 - x) L) + kCF kCA (-340/9 (1 - x) - 16 (1 + x) (d + L M) - 44/3 (1 - x) L + 8 x L^2 - 16 x z)
    + kCF^2 (-72 (1 - x) + 32 (1 + x) (d + L M) - 8 (5 + 4 x) L + 16 (1 - x) N1 L - 8 (1 + x) L^2 + 16 (1 + x) z)];
z2psS[x_] := kCF knf (8 (1 - x) + 4 (3 - x) Log[x] + 2 (2 + x) Log[x]^2);
z2pT[x_] := With[{L = Log[x], M = Log[1 + x], N1 = Log[1 - x], d = PolyLog[2, -x], z = Zeta[2]},
   kCF knf (40/9 (1 - x) + 8/3 (1 - x) L) + kCF kCA (-844/9 (1 - x) - 4/3 (29 + 7 x) L + 16 (1 + x) (L M + d) - 8 L^2 + 16 z)
    + kCF^2 (40 (1 - x) + 8 (2 + x) L - 16 (1 - x) N1 L - 32 (1 + x) (L M + d) + 8 (3 - x) L^2 - 16 (1 + x) z)];
z2mT[x_] := With[{L = Log[x], M = Log[1 + x], N1 = Log[1 - x], d = PolyLog[2, -x], z = Zeta[2]},
   kCF knf (40/9 (1 - x) + 8/3 (1 - x) L) + kCF kCA (-340/9 (1 - x) - 16 (1 + x) (d + L M) - 44/3 (1 - x) L + 16 (1 + x) L^2 - 8 (2 + x) L^2 - 16 x z)
    + kCF^2 (-72 (1 - x) + 32 (1 + x) (d + L M) - 8 (4 + 5 x) L - 32 (1 + x) L^2 - 16 (1 - x) N1 L + 8 (5 + x) L^2 + 16 (1 + x) z)];
z2psT[x_] := kCF knf (8 (1 - x) + 4 (3 x - 1) Log[x] - 2 (1 + 2 x) Log[x]^2);
z2f["in"] = <|"u<-u" -> Function[x, (z2pS[x] + z2mS[x])/2 + z2psS[x]/(2 knf)], "ub<-u" -> Function[x, (z2pS[x] - z2mS[x])/2 + z2psS[x]/(2 knf)], "ps" -> Function[x, z2psS[x]/(2 knf)]|>;
z2f["out"] = <|"u<-u" -> Function[x, (z2pT[x] + z2mT[x])/2 + z2psT[x]/(2 knf)], "ub<-u" -> Function[x, (z2pT[x] - z2mT[x])/2 + z2psT[x]/(2 knf)], "ps" -> Function[x, z2psT[x]/(2 knf)]|>;
