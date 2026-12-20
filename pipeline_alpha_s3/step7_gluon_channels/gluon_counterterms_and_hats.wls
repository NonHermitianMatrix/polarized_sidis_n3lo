(* x432b_gct (2026-12-19, notes 245(i)) = x432_gct with the words evaluated once for all channels (gN called gEval per eps order,
   30 times for largely the same words). *)
(* x432_gct (2026-12-19, notes 245(h)): gluon channels qg, gq, gg at (3, -1/2, 1/3): counterterm, pole check and hats (x222c + x231c + x238c).
   CT = (2 b0/eps) omega_2 - (1/eps) Sum_lines w L + CT_1  (physical signs; omega_2 from w2G.m / w2Gg.m, lines ctl/ from x220c, CT_1 ct1g.m):
     qg: in u<-u (x) qg, in g<-u (x) gg, out g<-g (x) qg, out g<-u (x) qall
     gq: in g<-g (x) gq, in u<-g (x) allq, out u<-u (x) gq, out u<-g (x) gg
     gg: in g<-g (x) gg, in u<-g (x) qg [2(1+cm2)], out g<-g (x) gg, out g<-u (x) gq [2(1+cm2)]
   Generator sign sigma (item 242(m)): qg +1, gq -1, gg from the kappa of x217g (arg 2, default 1): Omega_phys = sigma Omega_gen.
   Pole check per monomial: sigma Re(Omega'/i) + den CT/9 = 0 at eps^-4..-1 (den = N^2 - 1 for gq, gg, x431).
   Hats as x238c: Fhat_r = alphaS^3 eq^2 (-9)/(128 Pi^4) F_r[R],  R = Sum_mono mono (sigma Re(Omega'/i)/den + CT/9) at eps^0,
   F_1 = -1/2 R_G + 2 xh^2 R_PP, F_2 = 12 xh^3 R_PP - xh R_G, xh = 1/4.  usage: x432_gct.wls [sumfile = sumg.m] [sigma_gg = 1] *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
$MaxExtraPrecision = 4000;
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
sfile = If[Length[args] >= 1, args[[1]], "sumg.m"]; sgg = If[Length[args] >= 2, ToExpression[args[[2]]], 1];
Get[odir <> "splitting_kernels.m"]; Get[odir <> "multiple_polylog_library.m"]; Get[odir <> "word_integrator.m"];
gNum[e_] := gN[e /. GG[u_, Yx_] :> gScal[u, Yx] /. ReD[x_] :> Re[N[x, 400]], 300];
w2o = Get[odir <> "w2G.m"]["w2"]; w2n = If[FileExistsQ[odir <> "w2Gg.m"], Get[odir <> "w2Gg.m"]["w2"], <||>];
ct1 = Get[odir <> "ct1g.m"];
sig = <|"qg" -> 1, "gq" -> -1, "gg" -> sgg|>; den = <|"qg" -> 1, "gq" -> SUNN^2 - 1, "gg" -> SUNN^2 - 1|>;
w2phys[ch_, p_] := Switch[ch, "qg", w2o[{"qg", p}], "gq", -w2o[{"gq", p}], "gg", If[KeyExistsQ[w2n, {"gg", p}], sgg w2n[{"gg", p}], $Failed]];
lines = <|"qg" -> {{"in_u_u_qg", 1}, {"in_g_u_gg", 1}, {"out_g_g_qg", 1}, {"out_g_u_qall", 1}},
   "gq" -> {{"in_g_g_gq", 1}, {"in_u_g_allq", 1}, {"out_u_u_gq", 1}, {"out_u_g_gg", 1}},
   "gg" -> {{"in_g_g_gg", 1}, {"in_u_g_qg", 2 (1 + cm2)}, {"out_g_g_gg", 1}, {"out_g_u_gq", 2 (1 + cm2)}}|>;
ser[l_, o0_] := Sum[l[[i]] eps^(o0 + i - 1), {i, Length[l]}];
mono[e_] := Association[(MapAt[# - 8 &, #1, 1] -> #2) & @@@ CoefficientRules[Expand[e SUNN^8], {SUNN, Nf, cm1, cm2}]];
om = If[FileExistsQ[odir <> "Kfam/" <> sfile], Get[odir <> "Kfam/" <> sfile], <||>]; Print["sum file ", sfile, ", files ", Length[Lookup[om, "files", {}]], "; sigma_gg = ", sgg];
oval[key_, j_] := With[{o = Lookup[om, Key[key], None]}, If[o === None, {0, True}, {Re[Lookup[Association[o["ser"]], j, 0]/I], j <= o["exactTo"]}]];
ctv = <||>; hats = <||>; worst = <||>; t0 = AbsoluteTime[];
(* x432b: all counterterms exact first; every distinct word G[w, 1] evaluated once (gEval at 300 digits), then substituted *)
ctx = <||>;
Do[Module[{files, L, w2, ct},
   files = (odir <> "ctl/" <> #[[1]] <> "_" <> p <> ".m" &) /@ lines[ch];
   w2 = w2phys[ch, p];
   If[! AllTrue[files, FileExistsQ] || w2 === $Failed, Print[ch, " ", p, ": missing ", Select[files, ! FileExistsQ[#] &], If[w2 === $Failed, " omega_2", ""]]; Continue[]];
   L = Total[MapThread[Function[{f, w}, With[{r = Get[f]}, w ser[r["total"], Min[r["ords"]]]]], {files, lines[ch][[All, 2]]}]];
   ct = 2 kb0/eps ser[w2, 2 - Length[w2]] - L/eps + ser[ct1[ch][p]["CT1"], -2];
   ct = Expand[ct]; ctx[{ch, p}] = Table[Coefficient[ct, eps, k]/9 /. GG[u_, Yx_] :> gScal[u, Yx] /. ReD[x_] :> Re[N[x, 400]], {k, -4, 0}]], {ch, Keys[lines]}, {p, {"G", "PP"}}];
wsAll = Union[Cases[Values[ctx], G[w_List, 1] :> w, Infinity]];
Print["counterterms exact; distinct words ", Length[wsAll], "  [", Round[AbsoluteTime[] - t0], " s]"];
If[! FreeQ[Values[ctx], Lreg], Print["FAIL: Lreg left"]; Exit[1]];
wRule = Dispatch[Join[{G[{}, 1] -> 1}, Thread[(G[#, 1] & /@ wsAll) -> gEval[wsAll, 300]]]];
Print["words evaluated  [", Round[AbsoluteTime[] - t0], " s]"];
Do[Module[{cto, keys, R, wst = 0},
   If[! KeyExistsQ[ctx, {ch, p}], Continue[]];
   cto = Table[{k, Expand[N[ctx[{ch, p}][[k + 5]] /. wRule, 300]]}, {k, -4, 0}];
   ctv[{ch, p}] = cto;
   (* pole check per monomial: sigma Omega' + den CT/9 *)
   keys = Union[Select[Keys[om], ListQ[#] && #[[1]] === ch <> "_UU" && #[[2]] === p &][[All, 3]], Flatten[Keys[mono[den[ch] #[[2]]]] & /@ cto, 1]];
   Print[ch, " ", p, ": sigma Re(Omega'/i) + den CT/9 per monomial {N, Nf, cm1, cm2}, eps^-4..-1:"];
   Do[Module[{row = Table[With[{o = oval[{ch <> "_UU", p, m}, j], c = Lookup[mono[den[ch] cto[[j + 5, 2]]], Key[m], 0]},
          {j, If[o[[2]], N[sig[ch] o[[1]] + c, 10], "n/e"], N[c, 10]}], {j, -4, -1}]},
      Print["  ", m, ": ", InputForm[row]];
      wst = Max[wst, Max[Cases[row, {_, v_?NumericQ, c_} :> Abs[v]/Max[1, Abs[c]]]]]], {m, keys}];
   worst[{ch, p}] = wst; Print["  largest relative residual ", ScientificForm[wst, 3]];
   R = Total[(With[{o = oval[{ch <> "_UU", p, #}, 0]}, If[o[[2]], sig[ch] o[[1]], Indeterminate]] SUNN^#[[1]] Nf^#[[2]] cm1^#[[3]] cm2^#[[4]]) & /@
        Select[Keys[om], ListQ[#] && #[[1]] === ch <> "_UU" && #[[2]] === p &][[All, 3]]]/den[ch] + cto[[5, 2]];
   hats[{ch, p}] = R], {ch, Keys[lines]}, {p, {"G", "PP"}}];
xh = 1/4; pref = (-9)/(128 Pi^4);
res = Association[Table[If[KeyExistsQ[hats, {ch, "G"}] && KeyExistsQ[hats, {ch, "PP"}],
     ch -> <|"F1" -> pref (-1/2 hats[{ch, "G"}] + 2 xh^2 hats[{ch, "PP"}]), "F2" -> pref (12 xh^3 hats[{ch, "PP"}] - xh hats[{ch, "G"}])|>, Nothing], {ch, Keys[lines]}]];
Do[Print[ch, " ", r, " / (alphaS^3 eq^2): ", N[Together[res[ch][r]], 12], "\n    at SUNN = 3: ", N[res[ch][r] /. SUNN -> 3, 12]], {ch, Keys[res]}, {r, {"F1", "F2"}}];
Put[<|"point" -> {3, -1/2, 1/3}, "units" -> "alphaS^3 eq^2, Q = mu = 1, full function at s23 > 0", "hats" -> res, "CT9" -> ctv, "poleResidual" -> worst, "sigma" -> sig|>,
  odir <> "hat_gluon_as3_point.m"];
Print["done"];
