(* x238c_hat (2026-12-16, notes item 244(w)) = x238b_hat with the sum file as argument (default sum206.m; other sum files write
   hat_fc_as3_point_<name>.m).  usage: quark_channel_hats.wls [sumfile] *)
(* x238b_hat (2026-12-16) = x238_hat with the LC check on the valence part A (see below).
   x238_hat (2026-12-14, notes item 242(y)): the O(alpha_s^3) hats beyond leading colour at the slice point (s, t, s23) = (3, -1/2, 1/3),
   Q = mu = 1, full function at s23 > 0 (items 151, 153):
     Fhat_r = alphaS^3 eq^2 (-9)/(128 Pi^4) Sum_mono mono F_r[Re(Omega/i) + CT/9 at eps^0],  mono = SUNN^a Nf^b cm1^c cm2^d (x222c),
     F_1 = -1/2 R_G + 2 xh^2 R_PP,  F_2 = 12 xh^3 R_PP - xh R_G,  xh = 1/(1 + s).
   Omega from Kfam/sum206.m (x206b_sum), CT/9 from ctfc.m.  Prints the exactness of every key, the largest relative pole residual, and the
   leading-colour check: the SUNN^3 coefficient of qq must equal item 153 (F1 = -0.8235616257, F2 = -0.4618715272 in alphaS^3 eq^2 N^3).
   Output nnlo/hat_fc_as3_point.m.  usage: x238_hat.wls *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; sfile = If[Length[args] >= 1, args[[1]], "sum206.m"];   (* x238c *)
om = Get[odir <> "Kfam/" <> sfile]; ct = Get[odir <> "ctfc.m"]; Print["x238c: sum file ", sfile];
Print["families without a transport: ", om["missing"]];
xh = 1/4; pref = (-9)/(128 Pi^4);
keys = Union[Select[Keys[om], ListQ], Keys[ct]];
val[k_, j_] := With[{o = Lookup[om, Key[k], None], c = Association[Rule @@@ Lookup[ct, Key[k], {}]]},
   {If[o === None, 0, Re[Lookup[Association[o["ser"]], j, 0]/I]] + Lookup[c, j, 0], o === None || j <= o["exactTo"]}];
notEx = Select[keys, ! val[#, 0][[2]] &];
Print["keys not exact through eps^0: ", Length[notEx], " ", InputForm[notEx]];
worst = Max[Table[With[{v = val[k, j], c = Lookup[Association[Rule @@@ Lookup[ct, Key[k], {}]], j, 0]}, If[v[[2]], Abs[N[v[[1]]]]/Max[1, Abs[N[c]]], 0]], {k, keys}, {j, -4, -1}]];
Print["largest relative pole residual |Re(Omega/i) + CT/9| / max(1, |CT/9|), eps^-4 .. eps^-1: ", ScientificForm[worst, 3]];
monoOf[m_] := SUNN^m[[1]] Nf^m[[2]] cm1^m[[3]] cm2^m[[4]];
res = Association[Table[ch -> Module[{R},
      R[p_] := Total[monoOf[#[[3]]] val[#, 0][[1]] & /@ Select[keys, #[[1]] === ch && #[[2]] === p &]];
      <|"F1" -> Expand[pref (-1/2 R["G"] + 2 xh^2 R["PP"])], "F2" -> Expand[pref (12 xh^3 R["PP"] - xh R["G"])]|>], {ch, {"qq_UU", "qqbar_UU"}}]];
Do[Print[ch, " ", r, " / (alphaS^3 eq^2): ", N[res[ch][r], 12]], {ch, Keys[res]}, {r, {"F1", "F2"}}];
(* x238b (2026-12-16, notes item 244(v)): T = A + (1 + cm1) B + (1 + cm2) C (item 105a), so the key without cm is A + B + C, the cm1 key B,
   the cm2 key C.  Item 153 is valence (A).  LC check on A = [cm^0] - [cm1] - [cm2] at SUNN^3, Nf^0; B and C at SUNN^3 printed. *)
lcP[x_] := N[Coefficient[Coefficient[x, SUNN, 3], Nf, 0], 12];
lcB = lcP[Coefficient[#, cm1, 1]] & /@ {res["qq_UU"]["F1"], res["qq_UU"]["F2"]}; lcC = lcP[Coefficient[#, cm2, 1]] & /@ {res["qq_UU"]["F1"], res["qq_UU"]["F2"]};
lc = (lcP[# /. {cm1 -> 0, cm2 -> 0}] & /@ {res["qq_UU"]["F1"], res["qq_UU"]["F2"]}) - lcB - lcC;
Print["SUNN^3 parts (Nf^0): B (one photon on a closed loop) ", lcB, "; C (both photons on a closed loop) ", lcC];
Print["leading-colour check (SUNN^3 of the valence part A of qq): ", lc, " vs item 153 {-0.8235616257, -0.4618715272}; differences ", lc - {-0.8235616257, -0.4618715272}];
Print["at SUNN = 3: ", Table[ch -> N[{res[ch]["F1"], res[ch]["F2"]} /. SUNN -> 3, 10], {ch, Keys[res]}]];
Put[<|"point" -> {3, -1/2, 1/3}, "units" -> "alphaS^3 eq^2, Q = mu = 1, full function at s23 > 0", "hats" -> res, "poleResidual" -> worst,
   "notExact" -> notEx|>, odir <> If[sfile === "sum206.m", "hat_fc_as3_point.m", "hat_fc_as3_point_" <> StringReplace[sfile, ".m" -> ""] <> ".m"]];
Print["done"];
