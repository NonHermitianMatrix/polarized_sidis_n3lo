(* transversity_qqbar_subtraction_double_poles.wls: Transversity, q qbar: terms with two splittings. *)
(* transversity_qqbar_subtraction_double_poles (2026-12-23, notes 245(i)) = transversity_qq_subtraction_double_poles for the channel qqbar of the transversity block: the Born term of qqbar vanishes and the LO
   kernel is diagonal, so CT_1 = -(1/(2 eps)) (P1_{qbar<-q} (x)_in + P1_{qbar<-q} (x)_out) omega_1^{qq,XX}; output ct1xb.m.  Former header follows. *)
(* transversity_qq_subtraction_double_poles (2026-12-23, notes 245(i)) = subtraction_double_poles_quark for the transversity block XX of qq: only the diagonal entries (a transversely
   polarized quark does not mix with gluons or, at this order of the Born term, with antiquarks); Born shape from born_fc_xx.m; LO kernel
   2 CF (2x/(1-x)_+ + 3/2 delta); NLO kernels of Vogelsang and Stratmann-Vogelsang at full colour; output ct1xx.m.  Original header follows. *)
(* x471b (2026-12-22, notes 245(i)): copy of the cluster script counterterm_one_loop_part_exact.wls run at any point: odir = $CTDIR (per-point directory with links to the point-independent inputs), {sv, tv, mv} = {$CTPT}; nothing else changed. *)
(* counterterm_one_loop_part_exact (2026-12-14, notes item 242(o)): the omega_1 part of the full-colour counterterm of qq and qqbar at (3, -1/2, 1/3),
   exact; replaces counterterm_one_loop_part (NIntegrate) and applies the normalization rules of item 242(m):
     omega_1 = 9 i Res_{s23=0} K0 = 9 i born_fc   and   omega_1^{gq} -> -omega_1^{gq}.
   CT_1 = (3 b0/(2 eps^2)) P (x) w1 - (1/(2 eps^2)) P^2 (x) w1 - (1/(2 eps)) P1 (x) w1  (item 242(b), entries as x215b).
   Exact pieces: two LO kernels at x0 (rational integrands, Integrate); the mixed in-out term on the curve s23(x, z) = 0 with the
   word integrator (word_integrator.m, as m57 mixC); time-like P1_qq with 2 [ln x P0] (x) P0 in closed form (m57 gpC).
   output nnlo/ct1x.m = <|ch -> <|p -> <|"Pw1" -> eps^0..2, "P2w1" -> eps^0..2, "P1w1" -> eps^0..1, "CT1" -> eps^-2..0, "num" -> ..|>|>|> *)
$HistoryLength = 0; odir = Environment["CTDIR"];
t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
Get[odir <> "splitting_kernels.m"]; Get[odir <> "multiple_polylog_library.m"]; Get[odir <> "word_integrator.m"];
{sv, tv, mv} = ToExpression["{" <> Environment["CTPT"] <> "}"]; xs = -tv/(mv - tv); zs = (sv - mv)/sv;
nxz = <|"G" -> {0, 0}, "PP" -> {-2, 0}|>; projs = Keys[nxz];
bfc = Get[odir <> "born_fc_xx.m"];
(* transversity kernels at x < 1, a_s = alpha_s/(4 pi) (Vogelsang hep-ph/9706511 eq. (43); Stratmann-Vogelsang hep-ph/0108241 eq. (16), (18)),
   label "u<-u" in this script = transversely polarized quark to transversely polarized quark *)
kTT[x_] := 2 x/(1 - x);
P1ST[x_] := 4 (kCF^2 ((1 - x) - (3/2 + 2 Log[1 - x]) Log[x] kTT[x]) + kCF kCA/2 (-(1 - x) + (67/9 + 11/3 Log[x] + Log[x]^2 - Pi^2/3) kTT[x])
     + kCF knf/3 (-Log[x] - 5/3) kTT[x]);
P1TT[z_] := P1ST[z] + 4 kCF^2 Log[z] kTT[z] (3 + 4 Log[1 - z] - 2 Log[z]);
(* quark to antiquark (Vogelsang eq. (44)), the same space-like and time-like (Stratmann-Vogelsang eq. (18)):
   4 CF (CF - CA/2) (-(1 - x) + 2 S2(x) dTP0(-x)), dTP0(-x) = -2x/(1 + x), S2 = -2 Li2(-x) - 2 ln x ln(1 + x) + ln^2 x/2 - pi^2/6 *)
S2f[x_] := -2 PolyLog[2, -x] - 2 Log[x] Log[1 + x] + Log[x]^2/2 - Pi^2/6;
P1QB[x_] := 4 kCF (kCF - kCA/2) (-(1 - x) - 4 x/(1 + x) S2f[x]);

cfB = <|"qq" -> 2 kCF|>; sB = <|"qq" -> 1|>;
bsh = Association[Table[ch -> Association[Table[p -> Factor[Together[9 I sB[ch] bfc[ch][p]/cfB[ch]]], {p, projs}]], {ch, Keys[cfB]}]];
If[! FreeQ[bsh, SUNN | Nf] || ! FreeQ[bsh, Complex], Print["colour or i left in the Born shapes: ", InputForm[bsh]]; Exit[1]];
Bf[ch_, p_][ss_, tt_] := bsh[ch][p] /. {s -> ss, t -> tt};
kt = <|"u<-u" -> {{2 kCF, Function[x, -2], 2, 3/2}}|>;
reg[tm_] := Function[x, tm[[2]][x] + tm[[3]]/(1 - x)];
inE[f_, ch_, p_] := f[xs] xs^(nxz[p][[1]] - 1) Bf[ch, p][xs (sv + 1) - 1, tv]/(mv - tv);
outE[f_, ch_, p_] := f[zs] zs^(nxz[p][[2]] - 1) Exp[2 eps Log[zs]] Bf[ch, p][sv, (tv + 1)/zs - 1]/sv;
ser[e_, n_] := Table[SeriesCoefficient[e, {eps, 0, k}], {k, 0, n}];
k1v[k_] := Function[x, Sum[tm[[1]] reg[tm][x], {tm, kt[k]}]];
(* two kernels at x0 < 1, exact (rational integrands) *)
ie[f_, a_, b_] := Integrate[Together[f], {yy, a, b}, Assumptions -> a < yy < b];
plusC[g_, x0_] := ie[(g[yy] - g[1])/(1 - yy), x0, 1] + g[1] Log[1 - x0];
c2[t1_, t2_, x0_] := Module[{r1 = t1[[2]], A1 = t1[[3]], B1 = t1[[4]], r2 = t2[[2]], A2 = t2[[3]], B2 = t2[[4]]},
   ie[r1[yy] r2[x0/yy]/yy, x0, 1] + A1 plusC[Function[y, r2[x0/y]/y], x0] + A2 plusC[Function[y, r1[x0/y]/y], x0]
   + A1 A2 (2 Log[1 - x0] - Log[x0])/(1 - x0) + B1 reg[t2][x0] + B2 reg[t1][x0]];
k2v[k1_, k2_, x0_] := With[{v = Sum[t1[[1]] t2[[1]] c2[t1, t2, x0], {t1, kt[k1]}, {t2, kt[k2]}]}, Function[x, v]];
(* mixed in-out term: Int_{xs}^1 dxi on the curve zeta(xi), variable y = xi - xs, words *)
mixS[t1_, t2_, ch_, p_] := Module[{nx = nxz[p][[1]], nz = nxz[p][[2]], sigp = 1 + sv - mv + tv, xi, spx, zeta, F, a1, a2, dz, Ig, ce, Yg = 1 - xs, lz, res},
   xi = xs + y; spx = xi (sv + 1) - 1; zeta = Together[(xi sigp - 1 - tv)/spx];
   If[Together[zeta /. y -> 0] =!= 1 || Together[zeta /. y -> Yg] =!= zs, Print["FAIL: curve end points"]; Exit[1]];
   F = xi^(nx - 1) zeta^(nz - 1) Exp[2 eps LZ] Bf[ch, p][spx, (tv + 1)/zeta - 1]/spx;
   a1 = t1[[3]] outE[reg[t2], ch, p]; a2 = t2[[3]] inE[reg[t1], ch, p]; dz = -D[zeta, y];
   Ig = reg[t1][xi] reg[t2][zeta] F - a1/(1 - xi) - a2 dz/(1 - zeta);
   ce = ser[Ig, 2];
   lz = lnW[zeta, y];
   xx = y;
   res = Table[toGG[integrateS[Merge[KeyValueMap[Function[{ex, cf}, fscale[fpow[lz, First[ex]], cf]], Association[CoefficientRules[Expand[ce[[i]]], {LZ}]]], Total], Yg], Yg], {i, 3}];
   res + ser[a1 Log[1 - xs] + a2 Log[1 - zs] + t1[[4]] outE[reg[t2], ch, p] + t2[[4]] inE[reg[t1], ch, p], 2]];
mixv[kin_, kout_, ch_, p_] := Sum[t1[[1]] t2[[1]] mixS[t1, t2, ch, p], {t1, kt[kin]}, {t2, kt[kout]}];
(* 2 [ln x P0] (x) P0 (qq) in closed form, m57 gpC: dTns = 8 CF^2 gp *)
gpE[z_] := Module[{Yg = 1 - z, yy2 = z + y, f},
   xx = y;
   f = <|{0, {-z}} -> Together[-kk2[yy2] (yy2^2 + z^2)/(yy2^2 y)], {0, {}} -> Together[-kk2[yy2]] gL[z]|>;
   toGG[integrateS[f, Yg], Yg] - gL[z] (-2 Log[1 - z] - z - z^2/2)];
kk2[x_] := (1 + x^2)/(1 - x);
P1Tx["u<-u"] = P1TT[zs]; P1Tx["ub<-u"] = P1QB[zs]; P1Sx = <|"u<-u" -> P1ST, "ub<-u" -> P1QB|>;
stamp["P1T in closed form"];
spec = <|"qqbar" -> <|"in1" -> {}, "out1" -> {}, "in2" -> {}, "out2" -> {}, "mix" -> {},
     "P1in" -> {{"ub<-u", "qq"}}, "P1out" -> {{"ub<-u", "qq"}}|>|>;
one[c_, p_] := Module[{sp = spec[c], pw, p2, p1, i2, o2},
   pw = ser[Sum[cfB[e[[2]]] inE[k1v[e[[1]]], e[[2]], p], {e, sp["in1"]}] + Sum[cfB[e[[2]]] outE[k1v[e[[1]]], e[[2]], p], {e, sp["out1"]}], 2];
   i2 = Sum[cfB[e[[3]]] inE[k2v[e[[1]], e[[2]], xs], e[[3]], p], {e, sp["in2"]}];
   o2 = Sum[cfB[e[[3]]] outE[k2v[e[[1]], e[[2]], zs], e[[3]], p], {e, sp["out2"]}];
   p2 = ser[i2 + o2, 2] + 2 Sum[cfB[e[[3]]] mixv[e[[1]], e[[2]], e[[3]], p], {e, sp["mix"]}];
   p1 = ser[Sum[cfB[e[[2]]] inE[P1Sx[e[[1]]], e[[2]], p], {e, sp["P1in"]}] + Sum[cfB[e[[2]]] outE[Function[x, P1Tx[e[[1]]]], e[[2]], p], {e, sp["P1out"]}], 1];
   <|"Pw1" -> pw, "P2w1" -> p2, "P1w1" -> p1,
     "CT1" -> {3 kb0/2 pw[[1]] - p2[[1]]/2, 3 kb0/2 pw[[2]] - p2[[2]]/2 - p1[[1]]/2, 3 kb0/2 pw[[3]] - p2[[3]]/2 - p1[[2]]/2}|>];
out = Association[Table[c -> Association[Table[p -> one[c, p], {p, projs}]], {c, Keys[spec]}]];
stamp["exact"];
colN[e_] := Association[Rule @@@ (({#1, N[#2, 16]} &) @@@ CoefficientRules[Expand[gNum[e] SUNN^8], {SUNN, Nf, cm1, cm2}])];
Do[out[c][p]["num"] = colN /@ out[c][p]["CT1"];
  Print[c, " ", p, ": CT1 eps^-2..0 (SUNN^8 times): ", InputForm[out[c][p]["num"]]],
  {c, Keys[spec]}, {p, projs}];
Put[out, odir <> "ct1xb.m"];
stamp["done"];
