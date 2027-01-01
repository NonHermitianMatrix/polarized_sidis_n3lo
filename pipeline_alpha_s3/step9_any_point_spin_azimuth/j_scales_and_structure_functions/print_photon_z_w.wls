(* print_photon_z_w.wls: Prints the results for photon, Z and W exchange at given scales. *)
(* z_ewshow (2026-12-28): photon, Z and W structure functions of the O(alphaS^3) hats from hatsf_<pt>.m by the rules of electroweak_couplings.m.
   usage: print_photon_z_w.wls <s> <t> <s23> <muF^2/Q^2> <muR^2/Q^2> [sin^2 theta_W = 0.2232];  output hatew_<pt>.m and a listing for incoming u and d quarks, N = 3, five flavours.
   Couplings (arXiv:2510.00100): photon v = e_f, a = 0;  Z: v = T3 - 2 e_f sin^2, a = T3;  W: per |V|^2, table ckm2 (diagonal by default).
   Pairs: AA = photon^2, AZ = interference (both orders), ZZ.  Observables {hp, hk, tau}: hp, hk = helicity of the incoming, detected parton, tau = 0 symmetric, 1 antisymmetric
   photon tensor; entries F_T, F_L, F_cos, F_cos2 (tau = 0), F_LL, F_LLcos (tau = 1).  Lepton and propagator factors are not included.
   Closed loops with one axial vertex are left out (zero for complete doublets), so for five flavours the b loop without its top partner is not included. *)
$HistoryLength = 0; D0 = "/path/to/workdir/detector_test/nnlo/"; Get[D0 <> "structure_function_projections.m"]; Get[D0 <> "electroweak_couplings.m"]; sgE = 1;
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; {s1, t1, y1} = ToExpression /@ args[[1 ;; 3]]; {mf, mr} = ToExpression /@ args[[4 ;; 5]];
sw = If[Length[args] >= 6, ToExpression[args[[6]]], 2232/10000]; pt = StringReplace[StringRiffle[ToString[InputForm[#]] & /@ {s1, t1, y1}, "_"], {"/" -> "o", "-" -> "m"}];
num = {SUNN -> 3, Nf -> 5, LF -> Log[N[mf, 60]], LR -> Log[N[mr/mf, 60]]}; h = Get[D0 <> "hatsf_" <> pt <> ".m"]["R"];
rd[b_, c_] := rd[b, c] = With[{x = h[b][c]}, If[! FreeQ[x, _Missing], Print["FAIL: missing block ", b, " ", c]; Exit[1]]; Expand[x /. num]];
B[c_] := B[c] = <|{0, 0} -> rd["UU", c], {1, 1} -> rd["HH", c], {1, 0} -> rd["polarized lepton, incoming parton", c], {0, 1} -> rd["polarized lepton, detected parton", c]|>;
one = {cm1 -> 1, cm2 -> 1}; prt = <|"qq" -> "qp", "qqbar" -> "qpb"|>;
X[c_] := X[c] = <|0 -> Expand[rd["UU", c] - (rd["UU", prt[c]] /. one)], 1 -> Expand[rd["polarized lepton, incoming parton", c] - (rd["polarized lepton, incoming parton", prt[c]] /. one)]|>;
S[c_] := <|0 -> rd["same side UU", c], 1 -> rd["same side EI", c]|>;
wn = <|{0, 0, 1} -> "loop WU", {1, 0, 0} -> "loop WI", {0, 1, 0} -> "loop WO", {1, 1, 1} -> "loop WH"|>;
WB["qqbar", __] := 0; WB[c_, hp_, hk_, tau_] := rd[wn[{hp, hk, tau}], c];
ef = <|"u" -> 2/3, "c" -> 2/3, "d" -> -1/3, "s" -> -1/3, "b" -> -1/3|>; t3 = <|"u" -> 1/2, "c" -> 1/2, "d" -> -1/2, "s" -> -1/2, "b" -> -1/2|>;
vC["A", f_] := ef[f]; aC["A", f_] := 0; vC["Z", f_] := t3[f] - 2 ef[f] sw; aC["Z", f_] := t3[f];
ckm2[u_, d_] := If[MemberQ[{{"u", "d"}, {"c", "s"}, {"d", "u"}, {"s", "c"}}, {u, d}], 1, 0];
pref = -9/(128 Pi^4); zero[tau_] := If[tau === 0, {0, 0, 0, 0}, {0, 0}];
fin[e_, tau_] := With[{l = If[ListQ[Expand[e]], Expand[e], zero[tau]]}, N[pref #, 14] & /@ If[tau === 0, sfS[l, {s1, t1, y1}], sfA[l, {s1, t1, y1}]]];
obs = Tuples[{0, 1}, 3]; oth = <|"u" -> {"c", "d"}, "d" -> {"s", "u"}|>;
res = <||>;
Do[res[{nm, q, ob}] = fin[ewNC[c, q, ob, bb], ob[[3]]], {bbn, {{"AA", {"A", "A"}}, {"AZ", {"A", "Z"}}, {"ZZ", {"Z", "Z"}}}}, {bb, {bbn[[2]]}}, {q, {"u", "d"}}, {c, {"qq", "qqbar", "qg", "gq", "gqbar"}}, {nm, {bbn[[1]] <> " " <> c}}, {ob, obs}];
Do[res[{bbn[[1]] <> " " <> c, {q, q2}, ob}] = fin[ewNC[c, {q, q2}, ob, bbn[[2]]], ob[[3]]], {bbn, {{"AA", {"A", "A"}}, {"AZ", {"A", "Z"}}, {"ZZ", {"Z", "Z"}}}}, {q, {"u", "d"}}, {q2, oth[q]}, {c, {"qp", "qpb"}}, {ob, obs}];
Do[res[{bbn[[1]] <> " gg", "g", ob}] = fin[ewNC["gg", ob, bbn[[2]]], ob[[3]]], {bbn, {{"AA", {"A", "A"}}, {"AZ", {"A", "Z"}}, {"ZZ", {"Z", "Z"}}}}, {ob, Select[obs, bit[Total[#]] === 0 &]}];
Do[res[{"W qq change", {"u", "d"}, ob}] = fin[ewW["qq change", {"u", "d"}, ob], ob[[3]]]; res[{"W qqbar change", {"u", "d"}, ob}] = fin[ewW["qqbar change", {"u", "d"}, ob], ob[[3]]];
   res[{"W qq same", "u", ob}] = fin[ewW["qq same", "u", ob], ob[[3]]]; res[{"W qqbar same", "u", ob}] = fin[ewW["qqbar same", "u", ob], ob[[3]]];
   Do[res[{"W " <> c <> " pair on p", "u", ob}] = fin[ewW["pair on p", c, "u", ob], ob[[3]]]; res[{"W " <> c <> " pair on k", "d", ob}] = fin[ewW["pair on k", c, "d", ob], ob[[3]]], {c, {"qp", "qpb"}}];
   res[{"W qg", "u", ob}] = fin[ewW["qg", "u", ob], ob[[3]]]; res[{"W gq", "d", ob}] = fin[ewW["gq", "d", 1, ob], ob[[3]]]; res[{"W gqbar", "d", ob}] = fin[ewW["gq", "d", -1, ob], ob[[3]]], {ob, obs}];
Do[res[{"W gg", "g", ob}] = fin[ewW["gg", ob], ob[[3]]], {ob, Select[obs, bit[Total[#]] === 0 &]}];
If[! FreeQ[res, _Missing | Indeterminate], Print["FAIL: undefined entries"]; Exit[1]];
(* gate: two photons must give back the photon blocks with cm1 = Sum_{f != q} e_f/e_q, cm2 = Sum_{f != q} e_f^2/e_q^2 (qp: cm1 = r, cm2 = r^2); observables with odd hp + hk + tau vanish *)
ph[b_, q_, tau_, r1_, r2_] := fin[ef[q]^2 (b /. {cm1 -> r1, cm2 -> r2}), tau];
gt = Flatten[{Table[With[{o = ob, v = res[{"AA " <> c, q, ob}], S1 = Total[Values[ef]]/ef[q] - 1, S2 = Total[Values[ef]^2]/ef[q]^2 - 1}, Values[v] - If[bit[Total[o]] === 0, Values[ph[B[c][o[[{1, 2}]]], q, o[[3]], S1, S2]], 0 Values[v]]], {c, {"qq", "qqbar", "qg", "gq"}}, {q, {"u", "d"}}, {ob, obs}],
   Table[With[{o = ob, v = res[{"AA " <> c, {q, q2}, ob}], r = ef[q2]/ef[q]}, Values[v] - If[bit[Total[o]] === 0, Values[ph[B[c][o[[{1, 2}]]], q, o[[3]], r, r^2]], 0 Values[v]]], {c, {"qp", "qpb"}}, {q, {"u", "d"}}, {q2, oth[q]}, {ob, obs}],
   Table[Values[res[{"AA gg", "g", ob}]] - Values[ph[B["gg"][ob[[{1, 2}]]] , "u", ob[[3]], Total[Values[ef]]/ef["u"] - 1, Total[Values[ef]^2]/ef["u"]^2 - 1]], {ob, Select[obs, bit[Total[#]] === 0 &]}]}];
Print["two photons against the photon blocks: ", Length[gt], " values, largest difference ", N[Max[Abs[gt]], 3]];
If[! TrueQ[Max[Abs[gt]] < 10^-8], Print["FAIL: two photons do not give the photon blocks"]; Exit[1]];
Put[res, D0 <> "hatew_" <> pt <> ".m"];
Print["alphaS(muR)^3, Q = 1, N = 3, five flavours, sin^2 = ", N[sw], ", muF^2 = ", mf, ", muR^2 = ", mr];
KeyValueMap[If[AnyTrue[Values[#2], # != 0 &], Print[#1[[1]], "  ", #1[[2]], "  ", #1[[3]], "  ", StringRiffle[KeyValueMap[#1 <> " " <> ToString[NumberForm[#2, 9, ExponentFunction -> (Null &)]] &, #2], "  "]]] &, res]; Print["done"];
