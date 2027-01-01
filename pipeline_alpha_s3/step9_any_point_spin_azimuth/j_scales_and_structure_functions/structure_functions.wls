(* structure_functions.wls: All structure functions at the point. *)
(* z_sfall (2026-12-28): all structure functions of the O(alphaS^3) hats at a point: photon exchange (every spin block, with cos phi, cos 2 phi, polarized lepton) and
   the blocks for Z and W exchange.  usage: structure_functions.wls <s> <t> <s23>;  reads hatmu_<pt>.m (scale_dependence), hatzmu_<set>_<pt>.m (z_mu), hatz_W?_<pt>.m (vector-axial loops);
   output hatsf_<pt>.m = <|"R" -> blocks {G, PP, PK, KK} or {EP, EK}, "photon" -> <|block -> <|channel -> <|structure function -> poly(LF, LR, SUNN, Nf, cm1, cm2)|>|>|>|>.
   Units alphaS^3 eq^2, Q = 1.  Helicity in the standard MSbar scheme.
   Checks, exact for one massless line with anticommuting gamma5, X = qq minus (q -> q' at equal charges):  EO = EI,  HH = UU  for PK, KK (qqbar: with the sign -1). *)
$HistoryLength = 0; D0 = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; {s1, t1, y1} = ToExpression /@ args[[1 ;; 3]];
pt = StringReplace[StringRiffle[ToString[InputForm[#]] & /@ {s1, t1, y1}, "_"], {"/" -> "o", "-" -> "m"}];
Get[D0 <> "azimuthal_sets.m"]; Get[D0 <> "structure_function_projections.m"]; sgE = 1; {xh, zh, bz, P2} = zfr[s1, t1, y1]; mv0 = -(s1 t1 + y1)/(1 + s1 + t1 - y1); pref = -9/(128 Pi^4);
If[P2 =!= zh^2 mv0, Print["FAIL: frame"]; Exit[1]];
ztag = Environment["ZTAG"] /. {$Failed -> "", s_String :> If[s === "", "", "." <> s]}; hm = Get[D0 <> "hatmu_" <> pt <> ".m"]; need[f_] := If[FileExistsQ[f], Get[f], Print["not available: ", FileNameTake[f]]; <||>];
rz[set_] := rz[set] = need[D0 <> "hatzmu_" <> set <> "_" <> pt <> ".m"]; rw[set_] := rw[set] = With[{h = need[D0 <> "hatz_" <> set <> "_" <> pt <> ztag <> ".m"]}, Lookup[h, "R", <||>]];
(* HH of qq, qqbar for PK, KK: one massless line X = qq minus (q -> q' at equal charges) has HH = UU (qqbar: -UU) in the standard scheme, the two-line part is HH of qp, qpb.
   (For G, PP both sides were computed independently: check below.) *)
one = {cm1 -> 1, cm2 -> 1};
rzH = With[{u = rz["UUz"], h = rz["HHz"]}, Join[h, If[AllTrue[Tuples[{{"qp", "qpb"}, {"PK", "KK"}}], KeyExistsQ[h, #] && KeyExistsQ[u, #] &],
     Association[Table[{e[[1]], p} -> Expand[e[[3]] (u[{e[[1]], p}] - (u[{e[[2]], p}] /. one)) + (h[{e[[2]], p}] /. one)], {e, {{"qq", "qp", 1}, {"qqbar", "qpb", -1}}}, {p, {"PK", "KK"}}] // Flatten], <||>]]];
gp[f_] := With[{a = f["F1"]/pref, b = f["F2"]/pref}, With[{pp = (b - 2 xh a)/(8 xh^3)}, {4 xh^2 pp - 2 a, pp}]];   (* {G, PP} from F1 = pref (-G/2 + 2 xh^2 PP), F2 = pref (12 xh^3 PP - xh G) *)
lk[a_, ks_] := Lookup[a, Key[#]] & /@ ks;
ex[l_] := If[MemberQ[l, _Missing], Missing[], Expand[l]];
sym[b_, ch_, set_, suf_: ""] := If[KeyExistsQ[hm, b] && KeyExistsQ[hm[b], ch <> suf], ex[Join[gp[hm[b][ch <> suf]], lk[If[set === "HHz", rzH, rz[set]], {{ch, "PK"}, {ch, "KK"}}]]], Missing[]];
asy[sg_, ch_, set_] := ex[sg lk[rz[set], {{ch, "EP"}, {ch, "EK"}}]];
main = {"qq", "qqbar", "qg", "gq", "gg"}; fc = {"qp", "qpb"};
blk = <|"UU" -> Association[Join[(# -> sym["UU", #, "UUz"]) & /@ main, (# -> sym["UU flavour change", #, "UUz"]) & /@ fc]],
   "HH" -> Association[Join[(# -> sym["HH, standard MSbar", #, "HHz"]) & /@ main, (# -> sym["HH flavour change, standard MSbar", #, "HHz"]) & /@ fc]],
   "polarized lepton, incoming parton" -> Association[(# -> asy[1, #, "EI"]) & /@ Join[main, fc]],
   "polarized lepton, detected parton" -> Association[(# -> asy[-1, #, "EO"]) & /@ Join[main, fc]],
   "TT" -> <|"qq" -> sym["TT qq", "qq", "XXz", "_XX"], "qqbar" -> sym["TT qqbar", "qqbar", "XXz", "_XX"]|>,
   "linear gluon in" -> Association[(# -> sym["linear gluon in", #, "LIz"]) & /@ {"gq", "gg"}], "linear gluon out" -> Association[(# -> sym["linear gluon out", #, "LOz"]) & /@ {"qg", "gg"}],
   "linear gluons 22" -> <|"gg" -> With[{k = SelectFirst[Keys[Lookup[hm, "linear gluons", <||>]], StringContainsQ[#, "22"] &]}, If[MissingQ[k], Missing[], ex[Join[gp[hm["linear gluons"][k]], lk[rz["L2z"], {{"gg", "PK"}, {"gg", "KK"}}]]]]]|>,
   "linear gluons 33" -> <|"gg" -> With[{k = SelectFirst[Keys[Lookup[hm, "linear gluons", <||>]], StringContainsQ[#, "33"] &]}, If[MissingQ[k], Missing[], ex[Join[gp[hm["linear gluons"][k]], lk[rz["L3z"], {{"gg", "PK"}, {"gg", "KK"}}]]]]]|>,
   "same side UU" -> Association[(# -> ex[lk[Join[rz["UUg"], rz["UUz"]], {{#, "G"}, {#, "PP"}, {#, "PK"}, {#, "KK"}}]]) & /@ {"qqS", "qbS"}],
   "same side EI" -> Association[(# -> asy[1, #, "EI"]) & /@ {"qqS", "qbS"}],
   "loop WU" -> Association[(# -> ex[2 xh/zh lk[rw["WU"], {{#, "EP"}, {#, "EK"}}]]) & /@ {"qq", "qg", "gq"}],
   "loop WI" -> Association[(# -> ex[2 xh/(zh mv0) lk[rw["WI"], {{#, "G"}, {#, "PP"}, {#, "PK"}, {#, "KK"}}]]) & /@ {"qq", "qg", "gq"}],
   "loop WO" -> Association[(# -> ex[2 xh/(zh mv0) lk[rw["WO"], {{#, "G"}, {#, "PP"}, {#, "PK"}, {#, "KK"}}]]) & /@ {"qg", "gq"}],
   "loop WH" -> Association[(# -> ex[2 xh/(zh mv0) lk[rw["WH"], {{#, "EP"}, {#, "EK"}}]]) & /@ {"qg", "gq"}]|>;
sf[l_] := Which[MissingQ[l], Missing[], Length[l] === 4, Expand[pref #] & /@ sfS[l, {s1, t1, y1}], True, Expand[pref #] & /@ sfA[l, {s1, t1, y1}]];
Put[<|"point" -> {s1, t1, y1}, "R" -> blk, "photon" -> Map[sf, blk, {2}]|>, D0 <> "hatsf_" <> pt <> ".m"];
(* valence checks, coefficient by coefficient *)
co[e_] := Association[CoefficientRules[Expand[SUNN^8 (e /. {LF -> 0, LR -> 0})], {SUNN, Nf, cm1, cm2}]];
X[b_, c_, q_] := If[MissingQ[blk[b][c]] || MissingQ[blk[b][q]], Missing[], blk[b][c] - (blk[b][q] /. one)];
neg[x_] := If[MissingQ[x], x, -x];
chk[nm_, a_, b_] := If[FreeQ[{a, b}, _Missing], Print["valence check ", nm, ": largest value ", N[Max[Abs[Flatten[Values[co[#]] & /@ a]]], 4], ", difference ",
     N[Table[Max[Append[Abs[Values[co[a[[i]] - b[[i]]]]], 0]], {i, Length[a]}], 3]], Print["valence check ", nm, ": input missing"]];
chk["qq HH - UU {G, PP, PK, KK} (PK, KK by construction)", X["UU", "qq", "qp"], X["HH", "qq", "qp"]]; chk["qqbar HH + UU", X["UU", "qqbar", "qpb"], neg[X["HH", "qqbar", "qpb"]]];
chk["qq EO - EI {EP, EK}", X["polarized lepton, incoming parton", "qq", "qp"], X["polarized lepton, detected parton", "qq", "qp"]];
chk["qqbar EO + EI", X["polarized lepton, incoming parton", "qqbar", "qpb"], neg[X["polarized lepton, detected parton", "qqbar", "qpb"]]];
Print["missing blocks: ", Flatten[KeyValueMap[Function[{b, v}, {b, #} & /@ Keys[Select[v, MissingQ]]], blk], 1]];
Do[If[! MissingQ[blk[b][ch]], Print["== ", b, " ", ch, ": ", InputForm[N[blk0 /. {LF -> 0, LR -> 0, SUNN -> 3}, 12]]]], {b, {"UU", "HH", "TT", "polarized lepton, incoming parton", "polarized lepton, detected parton"}}, {ch, Keys[blk[b]]}, {blk0, {sf[blk[b][ch]]}}];
Print["done"];
