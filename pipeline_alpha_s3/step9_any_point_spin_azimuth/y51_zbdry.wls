(* y51_zbdry.wls (2026-12-23, notes: T-odd blocks, second part): boundary rows of the pair-difference absorptive vector
     Z = Y'(pair 1) - Y'(pair 2),   Y'(pair) = phase space of the pair x absorptive part of the loop outside the s23 channel,
   for a family with two-pair masters.  Z solves the family system, so its boundary constants are the stored linear map "c" applied to
   modified row values G1[{"RHO", name, row, order}] (row = position in "rows", master = position in Masters[[S]]):
     master without a pair -> 0;  with pair 1 only -> + Im;  with pair 2 only -> - Im;
     master with both pairs: class -1 row -> Im[value with pair 1 collinear - value with pair 2 collinear] (regionSpecs of the pair
     library with okPairs restricted to one pair; the frame factor a b^eps of the row is fitted on the stored value and tested on the
     higher orders);  other classes -> 0, and the largest |Im| of the stored value is printed (it must be zero for the rule to hold).
   Output: Kfam/<fam><suf>_c166q_todd.m (the step-4 file with the new values; read by x200z_transport.wls cq=...), report in the log.
   usage: y51_zbdry.wls <fam> <suf> [pg = 60] *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; suf = args[[2]];
pg = If[Length[args] >= 3, ToExpression[args[[3]]], 60]; tag = "y51"; K = 0; jobs = {{fam, ""}};
Get[odir <> "gpl_intc.m"]; Get[odir <> "x109b_regionLP.m"]; Get[odir <> "gpl2.m"]; Get[odir <> "gpl3c.m"]; Get[odir <> "x110q_regspec.m"]; Get[odir <> "x124_tri3.m"]; Get[odir <> "x126_box2mh.m"]; Get[odir <> "b2can.m"]; Get[odir <> "x146_hbox.m"]; Get[odir <> "x148_ombox.m"]; Get[odir <> "x165b_rayspec.m"]; Get[odir <> "x165_pairspec10.m"]; Get[odir <> "x134_nestnum.m"]; Get[odir <> "x141_nestdot.m"]; Get[odir <> "x139_box2me.m"]; Get[odir <> "x111_box1b.m"]; okPairs = pairFile[fam, odir <> "allch_e/pairs_S.txt"]; {okTrips, okKites} = tripFile[fam, odir <> "allch_e/trips_g.txt"]; Get[odir <> "x111_factspec.m"]; DownValues[specRhsF] = DownValues[specRhs] /. specRhs -> specRhsF; Clear[specRhs];
Get[odir <> "x112_kite.m"]; Get[odir <> "x150_kite.m"]; Get[odir <> "x163_b2fix.m"]; Get[odir <> "x167b_b2fast.m"]; Get[odir <> "x164b_kitegen.m"];   (* x163: 0^0 in the x126 bubble words and jets *)   (* x110ze: F42 m43 kite region (notes item 176) *)
specRhs[sp_, lam_, k_, spv_, K_] := If[KeyExistsQ[sp, "kiteS"], kiteRhsG[lam, k, spv, K, sp["ksgn"], sp["kiteS"]], If[KeyExistsQ[sp, "kite"], kiteRhs[lam, k, spv, K, Lookup[sp, "kfac", -4]], If[KeyExistsQ[sp, "twinRhs"], With[{r = Expand[sp["twinRhs"]]}, Total[Table[eps^o Coefficient[r, eps, o], {o, Exponent[r, eps, Min], K}]]],
   specRhsF[sp, lam, k, spv, K]]]]; Get[odir <> "x111_eikspec2.m"]; Get[odir <> "x166_eikspec3.m"]; Get[odir <> "x127_eikin.m"]; Get[odir <> "x128_nest2.m"]; tfTwo = MemberQ[args, "tf2"]; DownValues[specRhsSlow] = DownValues[specRhsF] /. specRhsF -> specRhsSlow; If[! MemberQ[args, "slowrhs"], Get[odir <> "x158_fastrhs.m"];
  (* x166c: x158 replaced specRhsF as a whole and so dropped the "2fe" (x111_box1b) and "prod" (x111_factspec) wrappers; its fast function
     is the BASE of that chain (same term types as x110q's specRhs): install it as specRhsB0 and rebuild specRhsF from the saved chain *)
  DownValues[specRhsB0] = DownValues[specRhsF] /. specRhsF -> specRhsB0; DownValues[specRhsF] = DownValues[specRhsSlow] /. specRhsSlow -> specRhsF];   (* x158: order-by-order assembly of the rhs series *)

cfile = odir <> "Kfam/" <> fam <> suf <> "_c166q.m"; cf = Get[cfile];
(* the carried file of a numerator basis (_slnb) may not repeat the row list: then it is taken from the _sl file (same row numbers) *)
cfR = If[AllTrue[{"rows", "S", "Masters"}, KeyExistsQ[cf, #] &], cf, Print["row list from the _sl file"]; Get[odir <> "Kfam/" <> fam <> "_sl_c166q.m"]];
rows = cfR["rows"]; ms = List @@@ (cfR["Masters"][[cfR["S"]]]); g1 = cf["G1"]; kmin = cf["kmin"];
fl = Get[odir <> "allch_e/families.m"][fam];
prs = Select[Subsets[Range[9], {2}], fl[[#[[1]], 1]] == fl[[#[[2]], 1]] && MemberQ[{cX, -cX}, fl[[#[[2]], 2]] - fl[[#[[1]], 2]]] &];
stamp[fam, suf, ": ", Length[ms], " masters, ", Length[rows], " rows, pairs ", prs];
If[Length[prs] != 2, Print["STOP: the family does not have two pairs"]; Exit[2]];
has[idx_] := (idx[[#[[1]]]] > 0 && idx[[#[[2]]]] > 0) & /@ prs;
tags = Select[Keys[g1], MatchQ[#, G1[{"RHO", __}]] &];
If[AnyTrue[tags, Length[#[[1]]] != 4 &], Print["STOP: row placeholders of another form: ", Select[tags, Length[#[[1]]] != 4 &][[1]]]; Exit[2]];
used = Union[Cases[cf["c"], G1[{"RHO", __}], Infinity]];
byRow = GroupBy[tags, #[[1, 3]] &];
stamp["row placeholders: ", Length[tags], " in ", Length[byRow], " rows; used in c: ", Length[used]];
okPairs0 = pairFile[fam, odir <> "allch_e/pairs_S.txt"]; {okTrips, okKites} = tripFile[fam, odir <> "allch_e/trips_g.txt"];
(* numerical value of an exact series with words G1[w] = G(w; 1): the recipe of x200gch2 *)
numS[ex_] := Module[{ws = Union[Cases[ex, G1[_], Infinity]], reg, vals, rl},
   reg = Association[Table[g -> gclean[regG[g[[1]]]], {g, ws}]];
   vals = With[{need = DeleteCases[Union[Flatten[Keys /@ Values[reg], 1]], {}]}, If[need === {}, <||>, Association[Thread[need -> gEvalC[need, pg]]]]];
   rl = Table[g -> Total[KeyValueMap[#2 If[#1 === {}, 1, vals[#1]] &, reg[g]]], {g, ws}];
   N[ex /. Dispatch[rl], pg]];
(* class -1 value of a master with only the pair pr collinear, as an eps series through order Kq *)
pairVal[idx_, pr_, k0_, Kq_] := Module[{sps, sp},
   okPairs = okPairs0; okPairs[idx] = {pr};
   sps = Select[Quiet[regionSpecs[fl, idx]], #["cls"] === "-1" && Round[(#["aexp"] + eps) /. eps -> 0] == k0 &];
   okPairs = okPairs0;
   If[Length[sps] != 1, Return[{$Failed, Length[sps], Union[whyNone]}]];
   sp = sps[[1]]; numS[specRhs[sp, -1, k0, 1, Kq]]];
co[ex_, k_] := If[ex === 0, 0, Coefficient[ex, eps, k]];
new = <||>; rep = {}; imOther = 0; imNone = 0;
Do[Module[{row = rows[[r]], tg = byRow[r], idx, h, ks, vals, typ},
   If[row[[1]] =!= "region", Print["STOP: placeholders of a row of type ", row[[1]]]; Exit[2]];
   idx = ms[[row[[2]]]]; h = has[idx]; ks = Sort[tg[[All, 1, 4]]]; vals = Association[Table[x[[1, 4]] -> (x /. g1), {x, tg}]];
   typ = Which[h === {False, False}, "none", h === {True, False}, "p1", h === {False, True}, "p2", row[[3]] === "-1", "split", True, "both-other"];
   Switch[typ,
    "none", imNone = Max[imNone, Max[Abs[Im[Values[vals]]]]]; Do[new[G1[{"RHO", tg[[1, 1, 2]], r, k}]] = 0, {k, ks}],
    "p1", Do[new[G1[{"RHO", tg[[1, 1, 2]], r, k}]] = Im[vals[k]], {k, ks}],
    "p2", Do[new[G1[{"RHO", tg[[1, 1, 2]], r, k}]] = -Im[vals[k]], {k, ks}],
    "both-other", imOther = Max[imOther, Max[Abs[Im[Values[vals]]]]]; AppendTo[rep, {r, row, idx, "set to 0; max |Im| of the stored value", N[Max[Abs[Im[Values[vals]]]], 3]}];
      Do[new[G1[{"RHO", tg[[1, 1, 2]], r, k}]] = 0, {k, ks}],
    "split", Module[{k0 = row[[4]], Kq = Max[ks], op = Lookup[okPairs0, Key[idx], {}], p1, p2, v1 = 0, v2 = 0, tot, st, kl, a, b, fac, dev, z},
      p1 = Select[op, Sort[#] === prs[[1]] &]; p2 = Select[op, Sort[#] === prs[[2]] &];
      If[p1 =!= {}, v1 = pairVal[idx, p1[[1]], k0, Kq]]; If[p2 =!= {}, v2 = pairVal[idx, p2[[1]], k0, Kq]];
      If[! FreeQ[{v1, v2}, $Failed], Print["STOP: no class -1 spec for row ", r, " ", row, " ", idx, ": ", {v1, v2}]; Exit[3]];
      tot = v1 + v2; kl = Min[ks];
      If[co[tot, kl] == 0, Print["STOP: row ", r, " ", row, ": the pair values start at another order than the stored series ", ks]; Exit[3]];
      (* stored = tot a b^eps: a from the lowest order, log b from the next, the rest is the test *)
      a = Re[vals[kl]/co[tot, kl]]; b = If[Length[ks] > 1, Re[(vals[kl + 1] - a co[tot, kl + 1])/(a co[tot, kl])], 0];
      fac = a Normal[Series[Exp[b eps], {eps, 0, Kq - kl}]];
      dev = Max[Table[Abs[co[Expand[tot fac], k] - vals[k]]/Max[10^-40, Abs[vals[k]]], {k, ks}]];
      z = Expand[(v1 - v2) fac];
      Do[new[G1[{"RHO", tg[[1, 1, 2]], r, k}]] = Im[co[z, k]], {k, ks}];
      AppendTo[rep, {r, row, idx, "pairs in the file", op, "frame factor a, log b", N[{a, b}, 8], "Im of the ratios (must vanish)",
        N[{Im[vals[kl]/co[tot, kl]], If[Length[ks] > 1, Im[(vals[kl + 1] - a co[tot, kl + 1])/(a co[tot, kl])], 0]}, 3],
        "largest relative deviation of the stored series from (pair 1 + pair 2) x factor", N[dev, 3],
        "Im part pair 1, pair 2 at the lowest order", N[{Im[co[v1, kl]], Im[co[v2, kl]]}, 8]}];
      stamp["  row ", r, " ", row, " ", idx, ": split done, deviation ", N[dev, 3]]]]], {r, Keys[byRow]}];
Print["rows of two-pair masters:"]; Scan[Print["  ", InputForm[#]] &, rep];
Print["largest |Im| of stored values: rows of masters without a pair ", N[imNone, 3], "; rows of two-pair masters outside class -1 ", N[imOther, 3]];
If[Sort[Keys[new]] =!= Sort[tags], Print["STOP: not every placeholder got a value"]; Exit[4]];
cf2 = cf; cf2["G1"] = Join[g1, new];
out = odir <> "Kfam/" <> fam <> suf <> "_c166q_todd.m";
Put[cf2, out <> ".tmp"]; If[FileExistsQ[out], DeleteFile[out]]; RenameFile[out <> ".tmp", out];
stamp["written ", out, "; non-zero new values ", Count[Values[new], x_ /; x =!= 0 && x != 0], " of ", Length[new]];
