(* scale_dependence_azimuthal.wls: Scale dependence of the azimuthal, lepton-spin and Z, W sets. *)
(* z_mu (2026-12-28): scale dependence (formula of y193_mu.wls) and second-order helicity scheme term (formula of helicity_standard_msbar.wls) of the z sets at s23 > 0.
   usage: scale_dependence_azimuthal.wls <s> <t> <s23> <set> ..;  reads hatz_<set>_<pt>[.<ZTAG>].m, ctst/<pt>.<set>/, pt_<pt>_z/ct1z_<set>.m, bornz_<set>.m;
   output hatzmu_<set>_<pt>.m = <|{ch, projection} -> R(LF, LR; SUNN, Nf, cm1, cm2)|>, helicity legs in the standard MSbar scheme; valence check EO + EI = 0 and
   HHz = +- UUz is made in structure_functions.wls *)
$HistoryLength = 0; D0 = "/path/to/workdir/detector_test/nnlo/"; $MaxExtraPrecision = 4000;
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
{s1, t1, y1} = ToExpression /@ args[[1 ;; 3]]; pt = StringReplace[StringRiffle[ToString[InputForm[#]] & /@ {s1, t1, y1}, "_"], {"/" -> "o", "-" -> "m"}];
Get[D0 <> "splitting_kernels.m"]; Get[D0 <> "multiple_polylog_library.m"]; Get[D0 <> "word_integrator.m"];
gz[l_] := If[MatchQ[l, {0 ..}], l, gNum[l]];
gNum[e_] := gN[e /. GG[u_, Yx_] :> gScal[u, Yx] /. ReD[x_] :> Re[N[x, 400]], 150];
cv = {SUNN, Nf, cm1, cm2};
cln[e_] := Total[(Times @@ (cv^#1)) If[Abs[#2] < 10^-25, 0, Re[#2]] & @@@ CoefficientRules[Expand[e SUNN^8], cv]]/SUNN^8;
mx[e_] := Max[Append[Abs[Last /@ CoefficientRules[Expand[e SUNN^8], cv]], 0]];
readCT[{dir_, file_, ren_}] := Module[{g, c = <||>}, If[! FileExistsQ[dir <> "/" <> file], Print["  missing ", dir, "/", file]; Return[<||>]]; g = Get[dir <> "/" <> file];
   If[KeyExistsQ[g, "CT9"], KeyValueMap[(c[{If[ren === None, #1[[1]], ren], #1[[2]]}] = <|"dir" -> dir, "ch" -> #1[[1]], "ct" -> Association[Rule @@@ #2]|>) &, g["CT9"]],
    KeyValueMap[Function[{k, v}, With[{ch = First[StringSplit[k[[1]], "_"]]}, With[{old = Lookup[c, Key[{ch, k[[2]]}], <|"dir" -> dir, "ch" -> ch, "ct" -> <||>|>]},
         c[{ch, k[[2]]}] = Append[old, "ct" -> Merge[{old["ct"], (Times @@ (cv^k[[3]])) # & /@ Association[Rule @@@ v]}, Total]]]]], g]]; c];
Get[D0 <> "azimuthal_sets.m"]; Get[D0 <> "helicity_scheme_second_order.m"]; ztag = Environment["ZTAG"] /. {$Failed -> "", s_String :> If[s === "", "", "." <> s]};
xs = -t1/(y1 - t1); zs = (s1 - y1)/s1; cfB = <|"qq" -> 2 kCF, "qg" -> 2 kCF, "gq" -> 1|>; sB = <|"qq" -> 1, "qg" -> 1, "gq" -> -1|>;
tabI = <|"qq" -> {{"u<-u", "qq", 1}}, "qqbar" -> {{"ub<-u", "qq", 1}}, "qg" -> {{"u<-u", "qg", 1}, {"ub<-u", "qg", 1}, {"ps", "qg", 2 cm2}}, "qp" -> {{"ps", "qq", cm2}}, "qpb" -> {{"ps", "qq", cm2}}|>;
tabO = <|"qq" -> {{"u<-u", "qq", 1}}, "qqbar" -> {{"ub<-u", "qq", 1}}, "gq" -> {{"u<-u", "gq", 1}, {"ub<-u", "gq", 1}, {"ps", "gq", 2 cm2}}, "qp" -> {{"ps", "qq", 1}}, "qpb" -> {{"ps", "qq", 1}}|>;
z2t[set_, ch_, p_] := Module[{b = Get[D0 <> "bornz_" <> set <> ".m"], Bf, inE, outE},
   Bf[c_][ss_, tt_] := Together[9 I sB[c] b[c][p]/cfB[c]] /. {s -> ss, t -> tt, eps -> 0};
   inE[f_, c_] := f[xs] xs^(zpow[p][[1]] - 1) Bf[c][xs (s1 + 1) - 1, t1]/(y1 - t1); outE[f_, c_] := f[zs] zs^(zpow[p][[2]] - 1) Bf[c][s1, (t1 + 1)/zs - 1]/s1;
   cln[N[(If[zker[set][[1]] === "H", Sum[e[[3]] cfB[e[[2]]] inE[z2f["in"][e[[1]]], e[[2]]], {e, Lookup[tabI, ch, {}]}], 0]
      + If[zker[set][[2]] === "H", Sum[e[[3]] cfB[e[[2]]] outE[z2f["out"][e[[1]]], e[[2]]], {e, Lookup[tabO, ch, {}]}], 0])/9, 60]]];
fail = False;
Do[Module[{h = Get[D0 <> "hatz_" <> set <> "_" <> pt <> ztag <> ".m"], ct, c1, dir = D0 <> "ctst/" <> pt <> "." <> set, res = <||>, chk = {0, 0, 0}},
   ct = readCT[{dir, "ct9.m", None}]; c1 = Get[D0 <> "pt_" <> pt <> "_z/ct1z_" <> set <> ".m"];
   Do[Module[{ch = key[[1]], p = key[[2]], e = Lookup[ct, Key[key], None], one, Pw, w, c0, sc, W0, WL},
      If[e === None, Print["FAIL: no counterterm ", set, key]; fail = True; Continue[]];
      c0 = cln[9 Lookup[e["ct"], #, 0]] & /@ {-1, -2, -3, -4};
      {one, Pw} = If[KeyExistsQ[c1, ch], gz /@ {c1[ch][p]["CT1"], c1[ch][p]["Pw1"]}, {{0, 0, 0}, {0, 0, 0}}];
      w = Select[FileNames["in_*_" <> ch <> "_" <> p <> ".m", dir <> "/ctl"], StringSplit[FileBaseName[#], "_"][[4]] === ch &];
      w = If[w === {}, ConstantArray[0, 5], Get[First[w]]["w2"]]; sc = Max[mx[c0[[2]]], 1];
      chk = MapThread[Max, {chk, {Max[mx[c0[[3]]], mx[c0[[4]]]]/sc, mx[cln[c0[[2]] + one[[1]]]]/sc, If[MatchQ[Pw, {0 ..}] && MatchQ[w, {0 ..}], 0, mx[cln[w[[3]] + Pw[[1]]]]/Max[1, mx[Pw[[1]]]]]}}];
      W0 = w[[4]] + Pw[[2]]; WL = 2 w[[3]] + Pw[[1]];
      res[key] = h["R"][key] + z2t[set, ch, p] + {LF, LF^2, LR, LR LF} . (cln /@ {-c0[[1]] - one[[2]], (-c0[[2]] + one[[1]])/2, -2 kb0 W0, -2 kb0 WL})/9], {key, Keys[h["R"]]}];
   Print["== ", set, ": violation of  no eps^-3, eps^-4 | CT_-2 = -CT1_-2 | w2_-1 = -P w1:  ", InputForm[N[chk, 3]]];
   If[! TrueQ[Max[chk] < 10^-15], Print["FAIL: renormalization group check of ", set]; fail = True];
   Put[res, D0 <> "hatzmu_" <> set <> "_" <> pt <> ".m"]], {set, Drop[args, 3]}];
If[fail, Exit[1]]; Print["done"];
