(* splitting_kernels_with_gluon_nlo.m (2026-12-19, notes 245(h)): splitting_kernels.m plus the NLO kernels of the gluon channels, regular parts at x < 1, a_s = alpha_s/(4 pi).
   Read from the sources in literature/:
     P1S_qg, P1S_gg: MVV hep-ph/0404111 eq. (4.7)-(4.9) (MVV4.tex, labels eq:Pqg1, eq:Pgg1; delta(1-x) terms dropped);
     P1T_gq (q -> g, final g): Almasy-Moch-Vogt 1107.2263 eq. (2.10) (AMV1.tex, eq:PTgq1);
     P1T_gg = P1S_gg + delta P_gg, Moch-Vogt 0709.3899 eq. (14) (MV2.tex, eq:dPgg1).
   Labels "final<-initial"; per flavour: P1S["u<-g"] = P1S_qg/(2 nf), P1["ps"] = pure singlet q -> q' (q' != q, qbar) per flavour. *)
Get["/u/scratch/r/rushil/detector_test/nnlo/splitting_kernels.m"];
P1Sqg[x_] := Module[{h = hp[x], z2 = Zeta[2]},
   4 kCA knf (20/(9 x) - 2 + 25 x - 2 pqgF[-x] h["m10"] - 2 pqgF[x] h["11"] + x^2 (44/3 h["0"] - 218/9)
      + 4 (1 - x) (h["00"] - 2 h["0"] + x h["1"]) - 4 z2 x - 6 h["00"] + 9 h["0"])
   + 4 kCF knf (2 pqgF[x] (h["10"] + h["11"] + h["2"] - z2) + 4 x^2 (h["0"] + h["00"] + 5/2)
      + 2 (1 - x) (h["0"] + h["00"] - 2 x h["1"] + 29/4) - 15/2 - h["00"] - 1/2 h["0"])];
P1Sgg[x_] := Module[{h = hp[x], z2 = Zeta[2]},
   4 kCA knf (1 - x - 10/9 pggF[x] - 13/9 (1/x - x^2) - 2/3 (1 + x) h["0"])
   + 4 kCA^2 (27 + (1 + x) (11/3 h["0"] + 8 h["00"] - 27/2) + 2 pggF[-x] (h["00"] - 2 h["m10"] - z2) - 67/9 (1/x - x^2) - 12 h["0"]
      - 44/3 x^2 h["0"] + 2 pggF[x] (67/18 - z2 + h["00"] + 2 h["10"] + 2 h["2"]))
   + 4 kCF knf (2 h["0"] + 2/3 /x + 10/3 x^2 - 12 + (1 + x) (4 - 5 h["0"] - 2 h["00"]))];
dPgg[x_] := Module[{h = hp[x]},
   8 kCA^2 (pggF[x] (11/3 h["0"] - 4 (h["00"] + h["10"] + h["2"])) + (6 (1 - x) - 22/3 (1/x - x^2)) h["0"] - 8 (1 + x) h["00"])
   - 16/3 kCA knf pggF[x] h["0"]
   + 8 kCF knf (20/(9 x) + 3 + x - 56/9 x^2 + (4 + 6 x + 4/3 (1/x + x^2)) h["0"] + 2 (1 + x) h["00"])];
P1Tgq[x_] := Module[{h = hp[x], z2 = Zeta[2]},
   4 kCF^2 ((9 x - 1)/2 - (8 - x/2) h["0"] + (2 - x) h["00"] - 2 x h["1"] + 2 pgqF[x] (2 h["10"] + h["11"] - 2 h["2"]))
   + 4 kCF kCA (17/9 /x + 5 - x - 44/9 x^2 + 4 z2 - (6/x - 8 - 9 x - 8/3 x^2) h["0"] - (8/x + 4 + 6 x) h["00"] + 2 x h["1"]
      - 2 pgqF[-x] h["m10"] - 2 pgqF[x] (3 h["10"] + h["11"] - h["2"]))];
P1S["u<-g"][x_] := P1Sqg[x]/(2 knf);
P1S["g<-g"][x_] := P1Sgg[x];
P1S["ps"][x_] := P1Sps[x]/(2 knf);
P1Tg["g<-u"][x_] := P1Tgq[x];
P1Tg["g<-g"][x_] := P1Sgg[x] + dPgg[x];
P1Tg["ps"][x_] := (P1Sps[x] + dPps[x])/(2 knf);
P1Tg["u<-g"][x_] := P1Tqg[x]/(2 knf);
