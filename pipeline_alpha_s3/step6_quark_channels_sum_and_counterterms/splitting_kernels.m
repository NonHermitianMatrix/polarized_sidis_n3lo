(* splitting_kernels.m (2026-12-14, notes item 242(c)): splitting kernels per flavour in the world of one tagged flavour u,
   a_s = alpha_s/(4 pi), colour via SUNN, Nf.  Only regular parts at x < 1 (the counterterm needs them at x0, z0 < 1 for the Born
   terms); LO kernels also as {regular, coefficient of [1/(1-x)]_+, coefficient of delta(1-x)} for convolutions.
   Sources: LO standard; P1 space-like non-singlet MVV hep-ph/0403192 eq. (4.6)-(4.7); pure singlet and g<-q MVV hep-ph/0404111
   eq. (4.7), (4.9); time-like non-singlet = space-like + 2 [ln x P0] (x) P0 for both signs (DMS, MMV hep-ph/0604053 eq. (18));
   time-like pure singlet = space-like + delta P_ps (Moch-Vogt 0709.3899 eq. (14)); time-like g -> q from Almasy-Moch-Vogt
   1107.2263 eq. (2.10), divided by 2 nf per flavour.  HPLs of weight <= 2 in closed form. *)
kCF = (SUNN^2 - 1)/(2 SUNN); kCA = SUNN; knf = Nf; kb0 = 11/3 SUNN - 2/3 Nf;
pqqF[x_] := 2/(1 - x) - 1 - x; pgqF[x_] := 2/x - 2 + x; pqgF[x_] := 1 - 2 x + 2 x^2; pggF[x_] := 1/(1 - x) + 1/x - 2 + x - x^2;
hp[x_] := <|"0" -> Log[x], "1" -> -Log[1 - x], "00" -> Log[x]^2/2, "11" -> Log[1 - x]^2/2, "2" -> PolyLog[2, x],
    "10" -> -Log[x] Log[1 - x] - PolyLog[2, x], "m10" -> Log[x] Log[1 + x] + PolyLog[2, -x]|>;
(* LO as {regular part, plus coefficient A of [1/(1-x)]_+, delta coefficient B}; labels "final<-initial" *)
lo = <|"u<-u" -> {Function[x, 2 kCF (-1 - x)], 4 kCF, 3 kCF}, "g<-u" -> {Function[x, 2 kCF pgqF[x]], 0, 0},
    "u<-g" -> {Function[x, pqgF[x]], 0, 0}, "g<-g" -> {Function[x, 4 kCA (1/x - 2 + x - x^2)], 4 kCA, kb0}|>;
loReg[k_][x_] := lo[k][[1]][x] + lo[k][[2]]/(1 - x);
(* NLO space-like *)
P1Sp[x_] := Module[{h = hp[x], z2 = Zeta[2]},
   4 kCA kCF (pqqF[x] (67/18 - z2 + 11/6 h["0"] + h["00"]) + pqqF[-x] (z2 + 2 h["m10"] - h["00"]) + 14/3 (1 - x))
   - 4 kCF knf (pqqF[x] (5/9 + h["0"]/3) + 2/3 (1 - x))
   + 4 kCF^2 (2 pqqF[x] (h["10"] - 3/4 h["0"] + h["2"]) - 2 pqqF[-x] (z2 + 2 h["m10"] - h["00"]) - (1 - x) (1 - 3/2 h["0"]) - h["0"] - (1 + x) h["00"])];
P1Sm[x_] := P1Sp[x] + Module[{h = hp[x], z2 = Zeta[2]}, 16 kCF (kCF - kCA/2) (pqqF[-x] (z2 + 2 h["m10"] - h["00"]) - 2 (1 - x) - (1 + x) h["0"])];
P1Sps[x_] := Module[{h = hp[x]}, 4 kCF knf (20/(9 x) - 2 + 6 x - 4 h["0"] + x^2 (8/3 h["0"] - 56/9) + (1 + x) (5 h["0"] - 2 h["00"]))];
P1Sgq[x_] := Module[{h = hp[x], z2 = Zeta[2]},
   4 kCA kCF (1/x + 2 pgqF[x] (h["10"] + h["11"] + h["2"] - 11/6 h["1"]) - x^2 (8/3 h["0"] - 44/9) + 4 z2 - 2 - 7 h["0"] + 2 h["00"]
      - 2 h["1"] x + (1 + x) (2 h["00"] - 5 h["0"] + 37/9) - 2 pgqF[-x] h["m10"])
   - 4 kCF knf (2/3 x - pgqF[x] (2/3 h["1"] - 10/9))
   + 4 kCF^2 (pgqF[x] (3 h["1"] - 2 h["11"]) + (1 + x) (h["00"] - 7/2 + 7/2 h["0"]) - 3 h["00"] + 1 - 3/2 h["0"] + 2 h["1"] x)];
(* NLO time-like pieces *)
dPps[x_] := Module[{h = hp[x]}, 8 kCF knf (-20/(9 x) - 3 - x + 56/9 x^2 - (3 + 7 x + 8/3 x^2) h["0"] + 2 (1 + x) h["00"])];
P1Tqg[x_] := Module[{h = hp[x], z2 = Zeta[2]},
   4 kCF knf (-6 + 23/2 x - 10 x^2 - (5/2 - 2 x - 2 x^2) h["0"] - (1 - 2 x + 4 x^2) h["00"] + 2 h["1"] + 2 pqgF[x] (-z2 + h["1"]/2 - 3 h["10"] - h["11"] + h["2"]))
   - 4/3 knf^2 (2 + 2 pqgF[x] (2/3 + h["0"] - h["1"]))
   + 4 kCA knf (-(20/x - 13 + 95 x - 178 x^2)/9 - 4 z2 x - (4 + 34 x + 4 x^2)/3 h["0"] + (2 + 12 x) h["00"] - 2 h["1"] - 2 pqgF[-x] h["m10"]
      + 2 pqgF[x] (2 h["10"] - 5/6 h["1"] + h["11"] - 2 h["2"]))];
(* 2 [ln x P0_qq] (x) P0_qq at x < 1, numerically (as gp of m25b, times (2 CF)^2) *)
gL[x_] := Log[x] (1 + x^2)/(1 - x);
dTns[x0_?NumericQ, wp_] := 8 kCF^2 (NIntegrate[(1 + y^2)/(1 - y) (gL[x0/y]/y - gL[x0]), {y, x0, 1}, WorkingPrecision -> wp, PrecisionGoal -> wp - 15]
     - gL[x0] (-2 Log[1 - x0] - x0 - x0^2/2));
(* per flavour NLO kernels, regular parts *)
P1S["u<-u"][x_] := (P1Sp[x] + P1Sm[x])/2 + P1Sps[x]/(2 knf);
P1S["ub<-u"][x_] := (P1Sp[x] - P1Sm[x])/2 + P1Sps[x]/(2 knf);
P1S["g<-u"][x_] := P1Sgq[x];
P1T["u<-u", wp_][x_?NumericQ] := P1S["u<-u"][x] + dTns[x, wp] + dPps[x]/(2 knf);
P1T["ub<-u", wp_][x_?NumericQ] := P1S["ub<-u"][x] + dPps[x]/(2 knf);
P1T["u<-g", wp_][x_?NumericQ] := P1Tqg[x]/(2 knf);
(* LO (x) LO at x < 1: K = r + A [1/(1-x)]_+ + B delta; the plus parts are taken on the side where they are singular *)
plusConv[g_, x0_, wp_] := NIntegrate[(g[y] - g[1])/(1 - y), {y, x0, 1}, WorkingPrecision -> wp, PrecisionGoal -> wp - 15] + g[1] Log[1 - x0];
convLO[k1_, k2_, x0_?NumericQ, wp_] := Module[{r1 = lo[k1][[1]], A1 = lo[k1][[2]], B1 = lo[k1][[3]], r2 = lo[k2][[1]], A2 = lo[k2][[2]], B2 = lo[k2][[3]]},
   NIntegrate[r1[y] r2[x0/y]/y, {y, x0, 1}, WorkingPrecision -> wp, PrecisionGoal -> wp - 15]
   + A1 plusConv[Function[y, r2[x0/y]/y], x0, wp] + A2 plusConv[Function[y, r1[x0/y]/y], x0, wp]
   + A1 A2 (2 Log[1 - x0] - Log[x0])/(1 - x0)
   + B1 loReg[k2][x0] + B2 loReg[k1][x0]];
