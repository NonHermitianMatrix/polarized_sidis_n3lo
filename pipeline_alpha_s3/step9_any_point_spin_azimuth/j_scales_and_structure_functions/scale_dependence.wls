(* scale_dependence.wls: Dependence of all results on muF and muR. *)
(* scale_dependence (2026-12-28) = y193_mu + the blocks "HH, standard MSbar", "HH flavour change, standard MSbar" (second-order helicity scheme term, hatz2_<pt>.m of helicity_standard_msbar.wls,
   which must run first).  Former header follows. *)
(* y193_mu (2026-12-28): scale dependence of the O(alphaS^3) hats at s23 > 0, all blocks, from the stored counterterm files; no integral is computed.
   Bare function: Omega ~ mu^(6 eps), omega_2 part of the counterterm CT2 ~ mu^(4 eps), omega_1 part CT1 ~ mu^(2 eps) (one mu^(2 eps) per bare
   coupling).  A common factor mu^(4 eps) drops out because the poles cancel, and Omega_(-k) = -CT_(-k), CT = CT1 + CT2.  With LF = ln(muF^2/Q^2), muR = muF:
      R(LF) = R(0) + Sum_(k = 1, 2) LF^k/k! [ -CT_(-k) + (-1)^k CT1_(-k) ]/9 .
   muR != muF: expansion parameter of omega_n is a' = -alphaS/(4 Pi), so with LR = ln(muR^2/muF^2)
      R -> R - 2 b0 LR W2(LF)/9,   W2(LF) = w2_0 + (P w1)_1 + LF (2 w2_(-1) + (P w1)_0)   (regular part of the O(alphaS^2) function;
   the stored w1 has the opposite sign of the expansion in a': CT_1 has -P^2 w1/2 where the inverse of the transition functions has +1/2).
   Checks: no pole below eps^-2;  CT_(-2) = -CT1_(-2);  w2_(-1) = -(P w1)_0  (all three follow from the renormalization group).
   usage: y193_mu.wls <s> <t> <s23>;  output hatmu_<pt>.m = <|block -> <|ch -> <|"F1", "F2" -> polynomial in LF, LR, SUNN, Nf, cm1, cm2|>|>|> *)
$HistoryLength = 0; D0 = "/path/to/workdir/detector_test/nnlo/"; $MaxExtraPrecision = 4000;
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
{s1, t1, y1} = ToExpression /@ args[[1 ;; 3]]; pt = StringReplace[StringRiffle[ToString[InputForm[#]] & /@ {s1, t1, y1}, "_"], {"/" -> "o", "-" -> "m"}];
Get[D0 <> "splitting_kernels.m"]; Get[D0 <> "multiple_polylog_library.m"]; Get[D0 <> "word_integrator.m"];
gNum[e_] := gN[e /. GG[u_, Yx_] :> gScal[u, Yx] /. ReD[x_] :> Re[N[x, 400]], 150];
cv = {SUNN, Nf, cm1, cm2};
cln[e_] := Total[(Times @@ (cv^#1)) If[Abs[#2] < 10^-25, 0, Re[#2]] & @@@ CoefficientRules[Expand[e SUNN^8], cv]]/SUNN^8;
mx[e_] := Max[Append[Abs[Last /@ CoefficientRules[Expand[e SUNN^8], cv]], 0]];
(* block -> {hat file, counterterm dirs {dir, file, rename}, CT1 file or None} *)
pdr = D0 <> "pt_" <> pt; odr = D0 <> "ctst/" <> pt;
blocks = <|"UU" -> {"hat518_", {{odr, "ctfc.m", None}, {odr, "ct9.m", None}}, {pdr <> "/ct1x.m", pdr <> "/ct1g.m"}},
   "UU flavour change" -> {"hatqo_", {{odr, "ctfcqo.m", None}}, {pdr <> "/ct1qo.m"}},
   "HH" -> {"hat518HH_", {{odr <> ".HH", "ct9.m", None}}, {pdr <> "_HH/ct1H.m"}},
   "HH flavour change" -> {"hatqoHH_", {{odr <> ".HHqo", "ctfcqo.m", None}}, {pdr <> "_HH/ct1qoH.m"}},
   "TT qq" -> {"hat518xx_", {{odr <> ".xx", "ctfc_xx.m", None}}, {pdr <> "_xx/ct1xx.m"}},
   "TT qqbar" -> {"hat518xb_", {{odr <> ".xb", "ctfc_xb.m", None}}, {pdr <> "_xb/ct1xb.m"}},
   "linear gluon in" -> {"hat518LLI_", {{odr <> ".LI", "ct9.m", None}}, {pdr <> "_LI/ct1L.m"}},
   "linear gluon out" -> {"hat518LLO_", {{odr <> ".LO", "ct9.m", None}}, {pdr <> "_LO/ct1L.m"}},
   "linear gluons" -> {"hat518LL_", {{odr <> ".L22", "ct9.m", "gg22"}, {odr <> ".L33", "ct9.m", "gg33"}}, {}},
   "T-odd" -> {"hat518TOd_", {{odr <> ".TO", "ct9.m", None}}, {}}|>;
readCT[{dir_, file_, ren_}] := Module[{g, c = <||>}, If[! FileExistsQ[dir <> "/" <> file], Print["  missing ", dir, "/", file]; Return[<||>]]; g = Get[dir <> "/" <> file];
   If[KeyExistsQ[g, "CT9"], KeyValueMap[(c[{If[ren === None, #1[[1]], ren], #1[[2]]}] = <|"dir" -> dir, "ch" -> #1[[1]], "ct" -> Association[Rule @@@ #2]|>) &, g["CT9"]],
    KeyValueMap[Function[{k, v}, With[{ch = First[StringSplit[k[[1]], "_"]]}, With[{old = Lookup[c, Key[{ch, k[[2]]}], <|"dir" -> dir, "ch" -> ch, "ct" -> <||>|>]},
         c[{ch, k[[2]]}] = Append[old, "ct" -> Merge[{old["ct"], (Times @@ (cv^k[[3]])) # & /@ Association[Rule @@@ v]}, Total]]]]], g]]; c];
xh = 1/(1 + s1); pref = (-9)/(128 Pi^4);
fmap[g_, pp_] := <|"F1" -> pref (-1/2 g + 2 xh^2 pp), "F2" -> pref (12 xh^3 pp - xh g)|>;
res = <||>; f2 = <||>; bad = {};
KeyValueMap[Function[{b, sp}, If[! FileExistsQ[D0 <> sp[[1]] <> pt <> ".m"], Print["== ", b, ": no hat file at this point"], Module[{h, ct, c1, chs, dR = <||>, w20 = <||>, chk = {0, 0, 0}},
    h = Get[D0 <> sp[[1]] <> pt <> ".m"]["hats"]; ct = Join @@ (readCT /@ sp[[2]]); c1 = Join @@ (If[FileExistsQ[#], Get[#], <||>] & /@ sp[[3]]); chs = Keys[h];
    Do[Module[{e = Lookup[ct, Key[{ch, p}], Lookup[ct, Key[{First[StringSplit[ch, "_"]], p}], None]], one, two, w, Pw, cm, c0, W0, WL, sc},
      If[e === None, Print["  ", b, " ", ch, " ", p, ": no counterterm entry"]; AppendTo[bad, {b, ch, p}]; dR[{ch, p}] = Indeterminate; Continue[]];
      c0 = cln[9 Lookup[e["ct"], #, 0]] & /@ {-1, -2, -3, -4};
      {one, Pw} = If[KeyExistsQ[c1, e["ch"]], {gNum[c1[e["ch"]][p]["CT1"]], gNum[c1[e["ch"]][p]["Pw1"]]}, {{0, 0, 0}, {0, 0, 0}}];
      w = Select[FileNames["in_*_" <> e["ch"] <> "_" <> p <> ".m", e["dir"] <> "/ctl"], StringSplit[FileBaseName[#], "_"][[4]] === e["ch"] &];
      w = If[w === {}, ConstantArray[0, 5], Get[First[w]]["w2"]];                 (* orders eps^-3 .. 1 *)
      sc = Max[mx[c0[[2]]], 1];
      chk = MapThread[Max, {chk, {Max[mx[c0[[3]]], mx[c0[[4]]]]/sc, mx[cln[c0[[2]] + one[[1]]]]/sc, If[Pw === {0, 0, 0} && MatchQ[w, {0 ..}], 0, mx[cln[w[[3]] + Pw[[1]]]]/Max[1, mx[Pw[[1]]]]]}}];
      W0 = w[[4]] + Pw[[2]]; WL = 2 w[[3]] + Pw[[1]];
      dR[{ch, p}] = cln /@ {-c0[[1]] - one[[2]], (-c0[[2]] + one[[1]])/2, -2 kb0 W0, -2 kb0 WL}/9; w20[{ch, p}] = cln[W0]], {ch, chs}, {p, {"G", "PP"}}];
    Print["== ", b, ": largest relative violation of  no eps^-3, eps^-4 | CT_-2 = -CT1_-2 | w2_-1 = -P w1:  ", InputForm[N[chk, 3]]];
    If[! TrueQ[Max[chk] < 10^-15], Print["FAIL: renormalization group check of block ", b]; AppendTo[bad, b]];
    res[b] = Association[Table[ch -> If[MemberQ[bad, {b, ch, _}], h[ch], Association[Table[r -> h[ch][r] + {LF, LF^2, LR, LR LF} . Table[fmap[dR[{ch, "G"}][[i]], dR[{ch, "PP"}][[i]]][r], {i, 4}], {r, {"F1", "F2"}}]]], {ch, chs}]];
    f2[b] = Association[Table[ch -> (Expand[Together[-4 Pi/9 #]] & /@ fmap[w20[{ch, "G"}], w20[{ch, "PP"}]]), {ch, Select[chs, KeyExistsQ[w20, {#, "G"}] &]}]]]]], blocks];
(* helicity blocks in the standard MSbar scheme: + second-order scheme term of helicity_standard_msbar.wls (no scale dependence at this order) *)
z2 = If[FileExistsQ[D0 <> "hatz2_" <> pt <> ".m"], Get[D0 <> "hatz2_" <> pt <> ".m"], <||>];
Do[If[KeyExistsQ[z2, b] && KeyExistsQ[res, b],
   If[Complement[Keys[res[b]], Keys[z2[b]]] =!= {}, Print["FAIL: scheme term missing for ", b, " ", Complement[Keys[res[b]], Keys[z2[b]]]]; AppendTo[bad, b],
    res[b <> ", standard MSbar"] = Association[Table[ch -> Association[Table[r -> res[b][ch][r] + z2[b][ch][r], {r, {"F1", "F2"}}]], {ch, Keys[res[b]]}]]],
   Print["== ", b, ": no scheme term or no hats at this point"]], {b, {"HH", "HH flavour change"}}];
Put[Append[res, "NLO regular part (alphaS^2 eq^2)" -> f2], D0 <> "hatmu_" <> pt <> ".m"];
Do[Print["NLO ", b, " ", ch, ": ", ToString[N[Expand[Values[f2[b][ch]] /. SUNN -> 3], 12], InputForm]], {b, {"UU", "HH"}}, {ch, Keys[Lookup[f2, b, <||>]]}];
If[bad =!= {}, Print["FAIL: not covered or failed: ", bad]; Exit[1]]; Print["done"];
