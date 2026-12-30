(* y51d_zbdry.wls (2026-12-24) = y51c_zbdry.wls with the loop over the class -1 terms of a factorised master written without the iterator
   name x: the terms contain the integration variable x of the libraries (hard box, 1/(1 + e1 x/e0)), so with x bound to the list element
   the element was evaluated inside itself without end (recursion limit in y51b, segmentation fault at the limit 8192 in y51c; always at
   the first factorised two-pair row, e.g. P1 row 51, master (1,0,0,1,1,1,1,1,0)).  For the same reason the row loop no longer binds the
   name r while library code runs (iterator rI, r inserted by With).  Nothing else changed. *)
(* y51c_zbdry.wls (2026-12-24) = y51b_zbdry.wls with $RecursionLimit = 8192 (y51b: the top-level loop was aborted by the recursion limit
   after the first class -1 row; five families), a stamp at every step of a class -1 row of a two-pair master (start, specs with their
   term types, part 1, part 2) and, at the end, the list of the rows whose placeholders got no value.  Nothing else changed. *)
(* y51b_zbdry.wls (2026-12-24, notes: T-odd blocks, second part) = y51_zbdry.wls with the definitions of the boundary driver that made the
   stored rows (x166y22_bdry_reg.wls: libraries with x165_pairspec11.m, the word-vector right-hand sides specRhsA, the word values), copied
   verbatim, instead of the older library of x174_keyval.wls (that one cannot build the class -1 specs of the kite masters, P3 row 8).
   Boundary rows of Z = Y'(pair 1) - Y'(pair 2) for a family with two-pair masters; row values G1[{"RHO", name, row, order}] of the step-4
   file (row = position in "rows", master = position in Masters[[S]]; no shifted rows in the twelve families) are replaced:
     master without a pair -> 0;  with pair 1 only -> + Im;  with pair 2 only -> - Im;
     master with both pairs, class -1 row (collinear pair x hard loop): the spec is rebuilt pair by pair (pair library: verified pairs
       restricted to one; factorised masters: the collinear factor of one loop times the hard factor of the other).  Only one pair at the
       row's power: + or - Im of the stored value.  Both: each part is evaluated as the driver does (specRhsA at the driver's Jacobian),
       the sum must reproduce the stored row (printed, stop above 10^-10), and the new value is Im[part 1 - part 2];
     other classes of two-pair masters -> 0, the largest |Im| of the stored values is printed (must vanish for the rule).
   Output Kfam/<fam><suf>_c166q_todd.m (read by x200z_transport.wls cq=...).   usage: y51b_zbdry.wls <fam> <suf> *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/"; $RecursionLimit = 8192;
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
myArgs = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = myArgs[[1]]; suf = myArgs[[2]];
args = {};   (* the option list of the driver: none, as in the production runs for these switches *)
Get[odir <> "gpl_intc.m"]; Get[odir <> "x109b_regionLP.m"]; Get[odir <> "gpl2.m"]; Get[odir <> "gpl3c.m"]; Get[odir <> "x110q_regspec.m"]; Get[odir <> "x124_tri3.m"]; Get[odir <> "x126_box2mh.m"]; Get[odir <> "b2can.m"]; Get[odir <> "x146_hbox.m"]; Get[odir <> "x148_ombox.m"]; Get[odir <> "x165c_rayspec.m"]; Get[odir <> "x165_pairspec11.m"]; Get[odir <> "x134_nestnum.m"]; Get[odir <> "x141_nestdot.m"]; Get[odir <> "x139_box2me.m"]; Get[odir <> "x111_box1b.m"]; Get[odir <> "x244e_box1c.m"]; Get[odir <> "x330_box1inv.m"]; okPairs = pairFile[fam, odir <> "allch_e/pairs_S.txt"]; {okTrips, okKites} = tripFile[fam, odir <> "allch_e/trips_g.txt"]; Get[odir <> "x111_factspec.m"]; DownValues[specRhsF] = DownValues[specRhs] /. specRhs -> specRhsF; Clear[specRhs];
Get[odir <> "x112_kite.m"]; Get[odir <> "x150_kite.m"]; Get[odir <> "x163_b2fix.m"]; Get[odir <> "x167b_b2fast.m"]; Get[odir <> "x164b_kitegen.m"];   (* x163: 0^0 in the x126 bubble words and jets *)   (* x110ze: F42 m43 kite region (notes item 176) *)
(* x166g (2026-12-12, notes items 218, 219): region constants from the store keyval/v (x176b_fill.wls: R at Jacobian 1 through eps^K_store);
   a row's right side is R |spv|^(lam eps) spv^k.  Used when the stored order suffices and class and exponent agree; else evaluated as before. *)
shardA = With[{q = Select[args, StringStartsQ[#, "shard="] &]}, If[q === {}, None, ToExpression /@ StringSplit[StringDrop[q[[1]], 6], "/"]]];   (* x166y *)
storeHits = 0; storeMiss = 0;
storeGet[sp_, K_] := storeGet[sp, K] = If[! (KeyExistsQ[sp, "sj"] && KeyExistsQ[sp, "sidx"]) || MemberQ[args, "nostore"], None,
   With[{file = With[{nm = fam <> "_" <> StringRiffle[ToString /@ sp["sidx"], "."] <> "_" <> ToString[sp["sj"]] <> ".m"}, Which[shardA === None && FileExistsQ[odir <> "keyval/vcd/" <> nm], odir <> "keyval/vcd/" <> nm, FileExistsQ[odir <> "keyval/vc4/" <> nm], odir <> "keyval/vc4/" <> nm, FileExistsQ[odir <> "keyval/vc/" <> nm], odir <> "keyval/vc/" <> nm, True, odir <> "keyval/v/" <> nm]]},
    If[! FileExistsQ[file], storeMiss++; None, With[{v = Get[file]},
      If[v["K"] >= K && v["cls"] === sp["cls"] && Expand[v["aexp"] - sp["aexp"]] === 0 && v["idx"] === sp["sidx"], storeHits++; v["value"], storeMiss++; None]]]]];
storeRhs[v_, lam_, k_, spv_, K_] := If[v === 0, 0, With[{lo = Exponent[v, eps, Min]}, With[{r = Expand[Normal[Series[Abs[spv]^(lam eps) spv^k, {eps, 0, Max[0, K - lo]}]] v]},
     Total[Table[eps^o Coefficient[r, eps, o], {o, lo, K}]]]]];
specRhs[sp_, lam_, k_, spv_, K_] := With[{v = storeGet[KeyTake[sp, {"sj", "sidx", "cls", "aexp"}], K]}, storeRhs[v, lam, k, spv, K]] /; storeGet[KeyTake[sp, {"sj", "sidx", "cls", "aexp"}], K] =!= None;
specRhs[sp_, lam_, k_, spv_, K_] := If[KeyExistsQ[sp, "kiteS"], kiteRhsG[lam, k, spv, K, sp["ksgn"], sp["kiteS"]], If[KeyExistsQ[sp, "kite"], kiteRhs[lam, k, spv, K, Lookup[sp, "kfac", -4]], If[KeyExistsQ[sp, "twinRhs"], With[{r = Expand[sp["twinRhs"]]}, Total[Table[eps^o Coefficient[r, eps, o], {o, Exponent[r, eps, Min], K}]]],
   specRhsF[sp, lam, k, spv, K]]]]; Get[odir <> "x111_eikspec2.m"]; Get[odir <> "x166_eikspec3.m"]; Get[odir <> "x207_eikspec4.m"]; Get[odir <> "x127_eikin.m"]; Get[odir <> "x128_nest2.m"]; tfTwo = MemberQ[args, "tf2"]; DownValues[specRhsSlow] = DownValues[specRhsF] /. specRhsF -> specRhsSlow; If[! MemberQ[args, "slowrhs"], Get[odir <> "x158_fastrhs.m"];
  (* x166c: x158 replaced specRhsF as a whole and so dropped the "2fe" (x111_box1b) and "prod" (x111_factspec) wrappers; its fast function
     is the BASE of that chain (same term types as x110q's specRhs): install it as specRhsB0 and rebuild specRhsF from the saved chain *)
  DownValues[specRhsB0] = DownValues[specRhsF] /. specRhsF -> specRhsB0; DownValues[specRhsF] = DownValues[specRhsSlow] /. specRhsSlow -> specRhsF];   (* x158: order-by-order assembly of the rhs series *)
(* x166i (notes item 222): triangle and two-mass-hard box term integrals from the transport-matrix evaluator (x179b_holo.m) *)
Get[odir <> "x186c_holo.m"]; Get[odir <> "x187c_hjnum.m"]; holoN = 0;
DownValues[t3SeriesRaw] = DownValues[t3Series] /. t3Series -> t3SeriesRaw; Clear[t3Series];
t3Series[a_, al_, b_, be_, rho_, facs_, key_, kk_] := If[MemberQ[{"u", "v"}, key] || hoBoxQ[key], holoN++; holoC[a, al, b, be, rho, facs, key, kk], t3SeriesRaw[a, al, b, be, rho, facs, key, kk]];
(* x166y4 (notes item 242(ae)): Euler terms through the holo reduction with the trivial chain "1" (Psi = 1, N = 0): exact forms lower
   t^a (1-t)^b R to simple poles, T = Sum_s c_s(eps) HJ_s; the basis integrals HJ_s of one twist (al, be, facs) are shared by every term,
   row and family with that twist.  Fallback eulerSeries: symbolic letters, al = 0 or be = 0 (holo throws), non-integer endpoint powers. *)
hoN["1"] := {{<||>}}; hoPsi0["1", k_] := {Boole[k == 0]};
hoPutDef[h_] := With[{f = odir <> "keyval/hj/" <> h <> ".def.m"}, If[! FileExistsQ[f],
    With[{tmp = f <> ".tmp" <> ToString[$ProcessID]}, Put[hoDefs[h], tmp]; RenameFile[tmp, f, OverwriteTarget -> True]]]];
eulRaw[eu_, kin_] := eulerSeries[eu[[1]], eu[[2]], eu[[3]], eu[[4]], eu[[5]], eu[[6]], kin];
eulTop[eu_, kin_] := If[MemberQ[args, "noeuh"] || ! FreeQ[eu, uu] || ! IntegerQ[eu[[1]]] || ! IntegerQ[eu[[3]]], eulRaw[eu, kin],
   With[{r = Catch[holoC[eu[[1]], eu[[2]], eu[[3]], eu[[4]], eu[[5]], eu[[6]], "1", kin]]},
    If[StringQ[r], eulRaw[eu, kin], hoPutDef[hoId["1", eu[[2]], eu[[4]], eu[[6]]]]; r]]];
hjTab = <||>;
hjVals[gs_List] := Module[{byh = GroupBy[gs, #[[1, 2]] &]},
   KeyValueMap[Function[{h, l}, Module[{file = odir <> "keyval/hj/" <> h <> ".num.m", miss},
       If[! KeyExistsQ[hjTab, h], hjTab[h] = If[FileExistsQ[file], Get[file], <||>]];
       miss = Select[l, ! KeyExistsQ[hjTab[h], Rest[Rest[#[[1]]]]] &];
       If[miss =!= {}, With[{def = If[KeyExistsQ[hoDefs, h], hoDefs[h], Get[odir <> "keyval/hj/" <> h <> ".def.m"]], poles = Union[miss[[All, 1, 3]]], kn = Max[miss[[All, 1, 5]]]},
         hjTab[h] = Join[hjTab[h], hjNum[def, poles, kn]]; stamp["   transport ", h, ": ", Length[poles], " poles computed here, orders 0..", kn]]]]], byh];
   Association[Table[g -> hjTab[g[[1, 2]]][Rest[Rest[g[[1]]]]], {g, gs}]]];
aAdd[l_List] := Select[Map[Expand, Merge[l, Total]], # =!= 0 &];
aScale[c_, a_Association] := If[c === 0, <||>, Map[c # &, a]];
exToA[ex_, Kx_] := With[{e = Expand[ex]}, If[e === 0, <||>, Select[Association[Table[n -> Select[<|{} -> Coefficient[e, eps, n]|>, # =!= 0 &],
       {n, Exponent[e, eps, Min], Kx}]], Length[#] > 0 &]]];
fastConvA[pre_, es_List, off_Integer, Kx_Integer, rp_] := Module[{jn, imin, lo, ps, out = <||>},
   If[pre === 0, Return[<||>, Module]];
   jn = Select[Range[Length[es]], Length[es[[#]]] > 0 &]; If[jn === {}, Return[<||>, Module]];
   imin = First[jn] + off; lo = lowOrdS[pre]; If[lo + imin > Kx, Return[<||>, Module]];
   ps = With[{sr = Series[pre, {eps, 0, Kx - imin}]}, Select[Table[{n, SeriesCoefficient[sr, n]}, {n, lo, Kx - imin}], #[[2]] =!= 0 &]];
   Do[With[{acc = aAdd[Join[{<||>}, Flatten[Table[With[{j = n - p[[1]] - off}, If[1 <= j <= Length[es] && Length[es[[j]]] > 0,
            {Map[(p[[2]] #) /. rp &, es[[j]]]}, {}]], {p, ps}], 1]]]}, If[Length[acc] > 0, out[n] = acc]], {n, lo + imin, Kx}];
   out];
(* x166b: every term type that specRhsA does not implement ("prod" of x111_factspec, "2fe" of x111_box1b, any later tag) goes through
   specRhs, which carries the whole handler chain; x166 only routed "prod", and "2fe" terms fell into the Euler branch unevaluated (F22). *)
fastTermQ[tm_] := tm[[2]] === None || ! (ListQ[tm[[2]]] && StringQ[tm[[2, 1]]]) || MemberQ[{"mf", "t3", "2f"}, tm[[2, 1]]];
specRhsA[sp_, lam_, k_, spv_, Kx_] := If[KeyExistsQ[sp, "kite"] || KeyExistsQ[sp, "kiteS"] || KeyExistsQ[sp, "twinRhs"] || ! AllTrue[sp["terms"], fastTermQ] || storeGet[KeyTake[sp, {"sj", "sidx", "cls", "aexp"}], Kx] =!= None, exToA[specRhs[sp, lam, k, spv, Kx], Kx],
   Module[{nrm = Sin[Pi sp["aexp"]]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k},
    Select[Merge[Function[tm, With[{pre = nrm tm[[1]]}, With[{kin = Max[0, Kx - lowOrdS[pre]]}, Which[
          tm[[2]] === None, exToA[Normal[Series[pre, {eps, 0, Kx}]], Kx],
          tm[[2, 1]] === "mf", fastConvA[pre, multiFoldSeries[tm[[2, 2]], tm[[2, 3]], kin, tm[[2, 4]]], -5, Kx, G1c -> G1],
          tm[[2, 1]] === "t3", fastConvA[pre, t3Series[tm[[2, 2]], tm[[2, 3]], tm[[2, 4]], tm[[2, 5]], tm[[2, 6]], tm[[2, 7]], tm[[2, 8]], kin], -3, Kx, {}],
          tm[[2, 1]] === "2f", fastConvA[pre, twoFoldSeries[tm[[2, 2]], tm[[2, 3]], kin], -1, Kx, G1c -> G1],
          True, With[{eu = tm[[2]]}, fastConvA[pre, eulTop[eu, kin], -3, Kx, {}]]]]]] /@ sp["terms"], aAdd],
     Length[#] > 0 &]]];
(* x166y9: box1 rows (closed four-corner form, x244) on word vectors.  b1Rhs built nrm pre Sum eps^o Sum c G1[w] as one expression, took
   Normal[Series[...]] of it, and exToA expanded it again: hours per row (the word integrals themselves take seconds, x244e stamps).
   Here the eps series of nrm pre (a few terms) is convolved with the order-by-order word vectors of b1Int (fastConvA), as for the other terms. *)
b1RhsA[sp_, lam_, k_, spv_, Kx_] := Module[{S, T, M, E23, ea, eb, R, pre, nrm, kin, iv, o1},
   {S, T, M, E23, ea, eb, R, pre} = sp["box1"];
   nrm = Sin[Pi sp["aexp"]]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k;
   kin = Max[0, Kx - lowOrdS[nrm pre]];
   iv = b1Int[S, T, M, E23, ea, eb, R, kin];
   If[Length[iv] == 0, Return[<||>, Module]];
   o1 = Min[Keys[iv]];
   fastConvA[nrm pre, Table[Lookup[iv, o, <||>], {o, o1, Max[Keys[iv]]}], o1 - 1, Kx, {}]];
DownValues[specRhsA0] = DownValues[specRhsA] /. specRhsA -> specRhsA0; Clear[specRhsA];
specRhsA[sp_, lam_, k_, spv_, Kx_] := If[KeyExistsQ[sp, "box1"] && ! KeyExistsQ[sp, "kite"] && ! KeyExistsQ[sp, "kiteS"] && ! KeyExistsQ[sp, "twinRhs"] &&
    Length[sp["terms"]] == 2 && AllTrue[sp["terms"], fe2Q] && ! MemberQ[args, "nob1"] && storeGet[KeyTake[sp, {"sj", "sidx", "cls", "aexp"}], Kx] === None,
   With[{r = Catch[b1RhsA[sp, lam, k, spv, Kx]]}, If[StringQ[r], Print["box1: ", r, " -> 2fe path"]; specRhsA0[sp, lam, k, spv, Kx], b1Stat["closed"]++; r]],
   specRhsA0[sp, lam, k, spv, Kx]];
aToEx[a_Association] := Total[Append[KeyValueMap[Function[{n, ws}, eps^n Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, ws]]], a], 0]];
parK = Max[0, With[{c = Environment["SLURM_CPUS_PER_TASK"]}, If[StringQ[c], ToExpression[c], 1]] - 1];   (* x166z *)
wvPart[gs_] := Module[{reg = Association[Table[g -> gclean[regG[g[[1]]]], {g, gs}]], vals},
   vals = With[{need = DeleteCases[Union[Flatten[Keys /@ Values[reg], 1]], {}]}, Association[Thread[need -> gEvalC[need, 25]]]];
   Association[Table[g -> Chop[Total[KeyValueMap[#2 If[#1 === {}, 1, vals[#1]] &, reg[g]]], 10^-25], {g, gs}]]];
(* x166z5: shared word-value table.  The words G(a_1..a_n; 1) of all families share one alphabet; every step-4 file stores its words at
   ~42 digits (keyval/g1tab/<F>.m, copied by x249_g1tab.py: 159386 distinct words, 95-100 % of a family's words).  A word found there is
   taken from it, only the others are computed (gEvalC, chunks in parallel).  Check: 60 table words recomputed; if one differs by more
   than 10^-20 the table is not used. *)
g1tabLoad[] := If[! ValueQ[g1cache], With[{fs = FileNames["*.m", odir <> "keyval/g1tab"]},
     g1cache = Merge[Get /@ fs, Last[SortBy[#, Precision]] &]; stamp["shared word table: ", Length[g1cache], " words from ", Length[fs], " step-4 files"]]];
wvCompute[gs_] := If[gs === {}, <||>, If[parK < 1 || Length[gs] < 2000, wvPart[gs],
     If[Length[Kernels[]] == 0, LaunchKernels[parK]; DistributeDefinitions[wvPart]];
     Join @@ ParallelMap[wvPart, Partition[Sort[gs], UpTo[Ceiling[Length[gs]/parK]]], Method -> "FinestGrained"]]];   (* x166z: chunks in parallel *)
wvAll[gs_] := Module[{hit, miss, chk, dv},
   g1tabLoad[];
   hit = Select[gs, NumberQ[Lookup[g1cache, #, None]] && Precision[g1cache[#]] >= 25 &]; miss = Complement[gs, hit];
   chk = RandomSample[hit, Min[60, Length[hit]]];
   dv = If[chk === {}, 0, With[{f = wvPart[chk]}, Max[Abs[N[Lookup[f, chk] - Lookup[g1cache, chk], 30]]/Max[1, Abs[N[Lookup[g1cache, chk], 30]]]]]];   (* x166z7: relative *)
   stamp["word values: ", Length[hit], " from the shared table (", Length[chk], " recomputed: max difference ", ScientificForm[N[dv, 3], 3], "), ", Length[miss], " computed"];
   If[dv > 10^-15, stamp["   shared table disagrees: all words computed"]; hit = {}; miss = gs];
   Join[AssociationThread[hit -> Lookup[g1cache, hit]], wvCompute[miss]]];
wordVals[exprs_] := (g1s = Union[Cases[exprs, G1[_], Infinity]];
   hjs = Select[g1s, MatchQ[#, G1[{"HJ", __}]] &]; g1s = Complement[g1s, hjs];
   g1v = wvAll[g1s];
   g1v = Join[g1v, hjVals[hjs]];
   stamp["GPL values: ", Length[g1s], " words, ", Length[hjs], " transport coefficients"];
   iws = Union[Cases[exprs, IW[_], Infinity]];
   If[iws =!= {}, Module[{forms = pinchData["forms"], nf, allw, L, idx, lk, rk, sg, dlf, rhsF, vend},
   nf = Length[forms]; allw = Union[Flatten[Table[Drop[w, j], {w, iws /. IW[w_] :> w}, {j, 0, Length[w] - 1}], 1]];
   L = Length[allw]; idx = Association[Thread[allw -> Range[L]]];
   lk = Table[First[w] + 1, {w, allw}]; rk = Table[If[Length[w] == 1, 1, idx[Rest[w]] + 1], {w, allw}];
   sg = Sign[N[yp - yb]];
   dlf = Function[Evaluate[tt], Evaluate[Prepend[Table[sg D[Log[forms[[f]]], y] /. y -> yb + sg tt, {f, nf}], 1/tt]]];
   rhsF[t_?NumericQ, vv_?VectorQ] := dlf[t][[lk]] Prepend[vv, 1][[rk]];
   vend = NDSolveValue[{vv'[yy] == rhsF[yy, vv[yy]], vv[10^-25] == ConstantArray[0, L]}, vv[N[sg (yp - yb), 60] - 10^-22], {yy, 10^-25, N[sg (yp - yb), 60] - 10^-22},
     WorkingPrecision -> 30, PrecisionGoal -> 20, AccuracyGoal -> 25, MaxSteps -> 10^6, Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   iwv = Association[Table[IW[allw[[k]]] -> vend[[k]], {k, L}]]], iwv = <||>]);
numV[x_] := N[x /. g1v /. iwv /. iwvB, 20];

iwvB = <||>;
cfile = odir <> "Kfam/" <> fam <> suf <> "_c166q.m"; cf = Get[cfile];
(* the carried file of a numerator basis (_slnb) does not repeat the row list: it is taken from the _sl file (same row numbers, tags <fam>_sl) *)
cfR = If[AllTrue[{"rows", "S", "Masters", "sub", "yb"}, KeyExistsQ[cf, #] &], cf, Print["row list from the _sl file"]; Get[odir <> "Kfam/" <> fam <> "_sl_c166q.m"]];
rows = cfR["rows"]; ms = List @@@ (cfR["Masters"][[cfR["S"]]]); g1 = cf["G1"];
spv = Together[D[cfR["sub"], y] /. y -> cfR["yb"]];
fl = Get[odir <> "allch_e/families.m"][fam];
prs = Select[Subsets[Range[9], {2}], fl[[#[[1]], 1]] == fl[[#[[2]], 1]] && MemberQ[{cX, -cX}, fl[[#[[2]], 2]] - fl[[#[[1]], 2]]] &];
stamp[fam, suf, ": ", Length[ms], " masters, ", Length[rows], " rows, pairs ", prs, ", Jacobian ", InputForm[spv]];
If[Length[prs] != 2, Print["STOP: the family does not have two pairs"]; Exit[2]];
has[idx_] := (idx[[#[[1]]]] > 0 && idx[[#[[2]]]] > 0) & /@ prs;
tags = Select[Keys[g1], MatchQ[#, G1[{"RHO", __}]] &];
If[tags === {} || AnyTrue[tags, Length[#[[1]]] != 4 &], Print["STOP: no row placeholders, or placeholders of another form"]; Exit[2]];
byRow = GroupBy[tags, #[[1, 3]] &];
stamp["row placeholders: ", Length[tags], " in ", Length[byRow], " rows; used in c: ", Length[Union[Cases[cf["c"], G1[{"RHO", __}], Infinity]]],
  "; other symbols in c: ", InputForm[Union[Cases[cf["c"], (h : Except[G1 | List | Plus | Times | Power | Rational | Complex | Log | Sqrt])[___] :> h, Infinity]]]];
okPairs0 = okPairs;
(* class -1 specs of a two-pair master at the row's power k0, pair by pair: {spec of pair 1 | None, spec of pair 2 | None} *)
pairSpecs[idx_, k0_] := Catch[Module[{res = {None, None}},
    If[factQ[fl, idx],
     Module[{nz = Select[Range[9], idx[[#]] != 0 &], ds, mem, co, hd, sg = (-1)^Total[idx], c1 = {}, kmn},
      ds = Union[(lineSgn[#] #) & /@ fl[[nz, 1]]];
      mem = Table[Table[{lineSgn[fl[[i, 1]]] fl[[i, 2]], idx[[i]]}, {i, Select[nz, lineSgn[fl[[#, 1]]] fl[[#, 1]] == v &]}], {v, ds}];
      whyNone = {}; co = collOne /@ mem; hd = hardOne /@ mem;
      Do[With[{c = co[[L]], h = hd[[3 - L]]}, If[ListQ[c] && h =!= {},
          AppendTo[c1, {Round[(c[[3]] + eps) /. eps -> 0], If[h === $Failed, $Failed,
             Table[If[t[[2]] === None, {sg c[[1]] t[[1]], c[[2]]}, {sg c[[1]] t[[1]], {"prod", c[[2]], t[[2]]}}], {t, h}]], c[[3]], ds[[L]]}]]], {L, 2}];
      If[c1 === {}, Throw[{$Failed, "factorised: no class -1 term"}]];
      kmn = Min[c1[[All, 1]]]; If[kmn != k0, Throw[{$Failed, "factorised: lowest power " <> ToString[kmn] <> ", row " <> ToString[k0]}]];
      Do[With[{ce = c1[[ic]]}, If[ce[[1]] == kmn, If[ce[[2]] === $Failed, Throw[{$Failed, {"factorised: hard part refused", Union[whyNone]}}]];
         With[{pp = Flatten[Position[prs, p_ /; lineSgn[fl[[p[[1]], 1]]] fl[[p[[1]], 1]] == ce[[4]], {1}, Heads -> False]]},
          If[Length[pp] != 1, Throw[{$Failed, "factorised: pair of the loop not unique"}]];
          res[[pp[[1]]]] = <|"cls" -> "-1", "aexp" -> ce[[3]], "terms" -> ce[[2]]|>]]], {ic, Length[c1]}]],
     Do[Module[{op = Select[Lookup[okPairs0, Key[idx], {}], Sort[#] === prs[[p]] &], sps},
        If[op =!= {},
         okPairs = okPairs0; okPairs[idx] = op;
         sps = Select[Quiet[regionSpecs[fl, idx]], #["cls"] === "-1" && Round[(#["aexp"] + eps) /. eps -> 0] == k0 &]; okPairs = okPairs0;
         If[Length[sps] > 1, Throw[{$Failed, {p, "several specs"}}]];
         If[Length[sps] == 0, With[{anyK = Select[Quiet[Block[{okPairs = Append[okPairs0, idx -> op]}, regionSpecs[fl, idx]]], #["cls"] === "-1" &]},
           If[anyK === {}, Throw[{$Failed, {p, "no class -1 spec", Union[whyNone]}}]]]];   (* a spec at another power: this pair does not enter the row *)
         If[Length[sps] == 1, res[[p]] = sps[[1]]]]], {p, 2}]];
    res]];
valEx[sp_, k0_, Kr_] := Expand[aToEx[specRhsA[KeyDrop[sp, {"sj", "sidx"}], -1, k0, spv, Kr]]];
numP[x_] := N[x /. g1v /. iwv, 30];
co[ex_, k_] := If[ex === 0, 0, Coefficient[ex, eps, k]];
serN[ex_, Kr_] := If[ex === 0, 0, Sum[eps^o numP[Coefficient[ex, eps, o]], {o, Exponent[ex, eps, Min], Kr}]];
new = <||>; rep = {}; imOther = 0; imNone = 0;
Do[With[{r = rI}, Module[{row = rows[[r]], tg = byRow[r], nm, idx, h, ks, vals, typ, set},
   If[row[[1]] =!= "region", Print["STOP: placeholders of a row of type ", row[[1]]]; Exit[2]];
   nm = tg[[1, 1, 2]]; idx = ms[[row[[2]]]]; h = has[idx]; ks = Sort[tg[[All, 1, 4]]]; vals = Association[Table[x[[1, 4]] -> (x /. g1), {x, tg}]];
   set[f_] := Do[new[G1[{"RHO", nm, r, k}]] = f[k], {k, ks}];
   typ = Which[h === {False, False}, "none", h === {True, False}, "p1", h === {False, True}, "p2", row[[3]] === "-1", "split", True, "both-other"];
   Switch[typ,
    "none", imNone = Max[imNone, Max[Abs[Im[Values[vals]]]]]; set[0 &],
    "p1", set[Im[vals[#]] &],
    "p2", set[-Im[vals[#]] &],
    "both-other", imOther = Max[imOther, Max[Abs[Im[Values[vals]]]]]; AppendTo[rep, {r, row, idx, "set to 0; largest |Im| of the stored value", N[Max[Abs[Im[Values[vals]]]], 3]}]; set[0 &],
    "split", Module[{k0 = row[[4]], ps, e1, e2, n1, n2, tot, kl = Min[ks], Kr = Max[ks], lowT, dl, dev},
      stamp["  row ", r, " ", row, " ", idx, ": class -1 row of a two-pair master, orders ", ks];
      ps = pairSpecs[idx, k0];
      If[MatchQ[ps, {$Failed, _}], Print["STOP: row ", r, " ", row, " ", idx, ": ", InputForm[ps[[2]]]]; Exit[3]];
      stamp["    specs per pair {keys, terms, term types}: ", InputForm[(If[AssociationQ[#], {Keys[#], Length[Lookup[#, "terms", {}]],
           Sort[Normal[Counts[(If[ListQ[#[[2]]] && StringQ[#[[2, 1]]], #[[2, 1]], If[#[[2]] === None, "none", "euler"]] &) /@ Lookup[#, "terms", {}]]]]}, #] &) /@ ps]];
      Which[ps === {None, None}, Print["STOP: row ", r, " ", row, " ", idx, ": no pair has a class -1 spec at this power"]; Exit[3],
       ps[[2]] === None, set[Im[vals[#]] &]; AppendTo[rep, {r, row, idx, "pair 1 alone at this power: + Im of the stored value"}],
       ps[[1]] === None, set[-Im[vals[#]] &]; AppendTo[rep, {r, row, idx, "pair 2 alone at this power: - Im of the stored value"}],
       True,
        Do[e1 = valEx[ps[[1]], k0, Kr]; stamp["    part 1 built to eps^", Kr]; e2 = valEx[ps[[2]], k0, Kr]; stamp["    part 2 built"];
         wordVals[{e1, e2}]; n1 = serN[e1, Kr]; n2 = serN[e2, Kr]; tot = n1 + n2;
         lowT = SelectFirst[Range[Exponent[tot + eps^-9 + eps^99, eps, Min], Kr], Abs[co[tot, #]] > 10^-18 &, None];
         If[lowT === None, Print["STOP: row ", r, " ", row, ": the two parts cancel in the sum"]; Exit[3]];
         dl = kl - lowT;                                 (* stored order o = power of eps o - dl *)
         If[Max[ks] - dl <= Kr, Break[]]; Kr = Max[ks] - dl, {2}];
        dev = Max[Table[Abs[co[tot, o - dl] - vals[o]]/Max[10^-30, Abs[vals[o]]], {o, ks}]];
        AppendTo[rep, {r, row, idx, "both pairs; terms", Length[ps[[1]]["terms"]], Length[ps[[2]]["terms"]], "order offset", dl,
          "largest relative deviation of part 1 + part 2 from the stored row", N[dev, 3],
          "lowest order: stored, part 1, part 2", N[{vals[kl], co[n1, kl - dl], co[n2, kl - dl]}, 10]}];
        stamp["  row ", r, " ", row, " ", idx, ": split, deviation ", N[dev, 3]];
        If[! (dev < 10^-10), Print["STOP: row ", r, " ", row, " ", idx, ": the two parts do not reproduce the stored row: ", InputForm[Last[rep]]]; Exit[4]];
        set[Im[co[n1 - n2, # - dl]] &]]]]]], {rI, Keys[byRow]}];
Print["rows of two-pair masters:"]; Scan[Print["  ", InputForm[#]] &, rep];
Print["largest |Im| of stored values: rows of masters without a pair ", N[imNone, 3], "; rows of two-pair masters outside class -1 ", N[imOther, 3]];
With[{miss = Complement[tags, Keys[new]]}, If[miss =!= {} || Length[new] != Length[tags],
   Print["STOP: placeholders without a value: ", Length[miss], " of ", Length[tags], ", rows ", InputForm[({#, rows[[#]], ms[[rows[[#, 2]]]]} &) /@ Union[miss[[All, 1, 3]]]]]; Exit[4]]];
cf2 = cf; cf2["G1"] = Join[g1, new];
out = odir <> "Kfam/" <> fam <> suf <> "_c166q_todd.m";
Put[cf2, out <> ".tmp"]; If[FileExistsQ[out], DeleteFile[out]]; RenameFile[out <> ".tmp", out];
stamp["written ", out, "; non-zero new values ", Count[Values[new], x_ /; x != 0], " of ", Length[new]];
