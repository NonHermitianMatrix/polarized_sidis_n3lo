(* x257f_hs (2026-12-23) = x257e_hs with the gate of definition he0e8w5 as option hgate=<number> (default 10^-40): in P2, P3, F36 some of
   its stored values are hjNum values (off by 4 10^-20), not the closed form, so the 10^-40 gate refused the series values.
   usage: x257f_hs.wls <tag> [hp=100] [gate=10^-9] [hgate=10^-15] *)
(* x257e_hs (2026-12-23, notes 245(i)) = x257d_hs with the gate against the stored hjNum values as option gate=<number> (default 10^-12)
   and the backup named .bak_hs1223 (made once).  Reason: the stored values of some definitions are only correct to 3 10^-11 (F37, F40,
   F41; NDSolve with PrecisionGoal 20), so the 10^-12 gate refused the series values (accuracy above 110 digits).
   usage: x257e_hs.wls <tag> [hp=100] [gate=10^-9] *)
(* x257d_hs (2026-12-19, notes 245(i)) = x257c with the HJ values from hjSer (series solution of the eps-triangular system, all
   poles and orders of a definition at once, endpoints by Frobenius in closed form) instead of the word expansion (91844 words, 3 h for
   one definition); words not re-evaluated here (x200gch2 pgall does it).  Writes c166q only if the values agree with the stored ones:
   he0e8w5 (closed form of x257/x257b, >= 45 digits) to 10^-40, the others (hjNum) to 10^-12.  Backup .bak_hs1219.
   x257c_hp (2026-12-19, notes 245(i)) = x257b at precision hp (default 100): ALL HJ values in closed form, ALL words of the G1 table and
   the row values RHO re-evaluated at hp digits (F15: 568 HJ/RHO values at 30.7 digits limit omega at eps^0 with P = 3); prints the counts
   by kind and the lowest precision after; backup .bak_hp1219; the keyval/hj cache is not touched.  usage: x257c_hp.wls <tag> [hp=100]
   x257b_hjfix (2026-12-17, notes item 244(ag)) = x257_hjfix for step-4 files without row placeholders too (keyval/rho/<tag>.m absent:
   no row values to recompute); backup .bak_hj1217.  Case: pole 3/4 of definition he0e8w5 (letters {0, 1}) in F25, F15: hjNum integrates on
   the real segment through the pole and returns 0 with accuracy -107.  The closed form passes above the pole (contour of gEvalC), as
   for the stored pole 1/4.
   x257_hjfix (2026-12-14, notes item 244(g)): HJ values of the factored step-4 files that hjNum returned without digits (accuracy < 25:
   definition he0e8w5 - letters {0, 1}, N_1 = -1 - gave 0``-75 in F12: hjNum integrates on [10^-32, 1 - 10^-32] at 40 digits, and
   1 - t near the end keeps 8 digits) replaced by the closed form of x252 (word sums G(0^j, s, w; 1), gEvalC at 45 digits); the row
   placeholders RHO (base keys "b" first) re-evaluated from keyval/rho/<tag>.m; the step-4 file rewritten (old one kept as .bak_hj1217);
   the closed-form numbers merged into keyval/hj/<hid>.num.m (the cache of hjVals), so later runs do not use hjNum for these keys.
   usage: x257_hjfix.wls <tag> ...   (tag = F12_sl; scan only with option scan) *)
$HistoryLength = 0; $MaxExtraPrecision = 4000; t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
odir = "/path/to/workdir/detector_test/nnlo/"; args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
hp = ToExpression[Lookup[Association[Rule @@@ (StringSplit[#, "="] & /@ Select[args, StringContainsQ[#, "="] &])], "hp", "100"]];
gate = ToExpression[Lookup[Association[Rule @@@ (StringSplit[#, "="] & /@ Select[args, StringContainsQ[#, "="] &])], "gate", "10^-12"]];
hgate = ToExpression[Lookup[Association[Rule @@@ (StringSplit[#, "="] & /@ Select[args, StringContainsQ[#, "="] &])], "hgate", "10^-40"]];
scanOnly = MemberQ[args, "scan"]; tags = Select[DeleteCases[args, "scan"], ! StringContainsQ[#, "="] &];
(* gEvalC, hjWords, numW copied unchanged from x252_hjw.wls (numW at 45 digits) *)
gEvalC[targets_List, prec_] := Module[{wp = prec + 20, words, lets, A, has1, xend, vals, c, r, d, K, ser, g, h, a, rho, ym, Lm, fr, f, u, Jr, cw, val, kap, q, tP, sc, sn, send, dd},
   words = SortBy[Union[Flatten[Table[Drop[w, k], {w, targets}, {k, 0, Length[w]}], 1]], Length];
   lets = Union[Flatten[words]];
   If[AnyTrue[words, # =!= {} && Last[#] === 0 &], Print["FAIL gEvalC: trailing zero ", InputForm[lets]]; Abort[]];
   A = N[lets, wp]; has1 = MemberQ[lets, 1];
   kap = Min[1/4, Min[Append[Abs[Im[Select[A, 0 < Re[#] < 1 && Im[#] != 0 &]]]/2, 1]]]; q = Sqrt[1 + kap^2];   (* exact 1/4 or at precision wp *)
   tP[x_] := x + I kap x (1 - x);
   rho = If[has1, Min[Abs[1 - #] & /@ N[DeleteCases[lets, 1], wp]], 0];
   send = If[has1, 1 - rho/(2 q), N[1, wp]];
   vals = Association[# -> If[# === {}, N[1, wp], N[0, wp]] & /@ words]; c = N[0, wp]; sc = N[0, wp];
   While[sc < send,
    r = Min[Abs[c - #] & /@ If[sc == 0, DeleteCases[A, x_ /; x == 0], A]]; sn = Min[sc + r/(2 q), send]; dd = tP[sn] - c; d = Abs[dd];
    K = Ceiling[wp Log[10]/Log[r/d]] + 5;
    ser = Association[{} -> Join[{N[1, wp]}, ConstantArray[0, K]]];
    Do[If[w =!= {}, a = First[w]; h = ser[Rest[w]]; g = ConstantArray[0, K + 1]; g[[1]] = vals[w];
       If[sc == 0 && a === 0, Do[g[[k + 1]] = h[[k + 1]]/k, {k, 1, K}],          (* x G' = G_rest at the origin *)
        Do[g[[k + 2]] = (h[[k + 1]] - k g[[k + 1]])/((k + 1) (c - a)), {k, 0, K - 1}]];
       ser[w] = g; vals[w] = g . (dd^Range[0, K])], {w, words}];
    sc = sn; c = tP[sc]];
   If[! has1, Return[vals[#] & /@ targets]];
   xend = c; K = Ceiling[wp Log[10]/Log[2]] + 5; ym = xend - 1; Lm = Log[1 - xend];
   fr = Association[{} -> {Join[{N[1, wp]}, ConstantArray[0, K]]}]; cw = Association[{} -> 1];
   Do[If[w =!= {}, a = First[w]; r = fr[Rest[w]]; Jr = Length[r] - 1;
      If[a =!= 1,
       u = ConstantArray[0, {Jr + 1, K + 1}];
       Do[u[[j + 1, k + 1]] = (r[[j + 1, k]] - u[[j + 1, k]])/(1 - a), {j, 0, Jr}, {k, 1, K}];
       f = ConstantArray[0, {Jr + 2, K + 1}];
       Do[f[[j + 1, k + 1]] = (u[[j + 1, k + 1]] - (j + 1) f[[j + 2, k + 1]])/k, {j, Jr, 0, -1}, {k, 1, K}];
       f = Most[f],
       f = ConstantArray[0, {Jr + 3, K + 1}];
       Do[f[[j + 2, 1]] = r[[j + 1, 1]]/(j + 1), {j, 0, Jr}];
       Do[f[[j + 1, k + 1]] = ((If[j <= Jr, r[[j + 1, k + 1]], 0]) - (j + 1) f[[j + 2, k + 1]])/k, {j, Jr + 1, 0, -1}, {k, 1, K}];
       f = Most[f]];
      val = Sum[Lm^j (f[[j + 1]] . (ym^Range[0, K])), {j, 0, Length[f] - 1}];
      f[[1, 1]] = vals[w] - val; cw[w] = f[[1, 1]]; fr[w] = f], {w, words}];
   cw[#] & /@ targets];
hjWords[def_, keys_] := Module[{Nt = def["Nt"], lets = def["lets"], al = def["al"], nmax = Max[keys[[All, 1, 5]]], dim, V, res = <||>},
   dim = Length[def["psi0"]];
   V[0] = <|{} -> Table[Coefficient[Expand[def["psi0"]], eps, d], {d, 0, nmax}]|>;
   V[k_] := V[k] = Select[Merge[Flatten[Table[If[AllTrue[Flatten[Nt[sg]], # === 0 &], {},
         KeyValueMap[Function[{w, vs}, Prepend[w, sg] -> Map[Expand[Nt[sg] . #] &, Take[vs, nmax - k + 1]]], V[k - 1]]], {sg, lets}]], Total],
       AnyTrue[Flatten[#], Function[e, e =!= 0]] &];
   Do[Module[{s = key[[1, 3]], q = key[[1, 4]], n = key[[1, 5]], acc = <||>},
      Do[If[! (s === 0 && k == 0), KeyValueMap[Function[{w, vs}, Do[With[{d = n - k - j}, If[d >= 0 && d + 1 <= Length[vs], With[{cq = vs[[d + 1, q]]},
             If[cq =!= 0, With[{wd = Join[ConstantArray[0, j], {s}, w]}, acc[wd] = Lookup[acc, Key[wd], 0] + (-al)^j cq]]]]], {j, 0, n - k}]], V[k]]],
       {k, 0, n}];
      res[key] = Select[Map[Expand, acc], # =!= 0 &]], {key, keys}];
   res];
Get[odir <> "gpl_intc.m"]; Get[odir <> "gpl2.m"];
(* hjSer[def, poles, Kn, prec] (2026-12-19, notes 245(i)): the transport coefficients HJ of one definition, all poles and orders at once,
   from the eps-triangular system itself instead of a word expansion.  F_0 = Psi0_0, F_n' = Sum_(sigma != 0) N_sigma F_(n-1)/(t - sigma)
   + N_0 (F_(n-1) - Psi0_(n-1))/t, G_N = Sum_j (al log t)^j/j! F_(N-j), HJ[s, N] = Int_0^1 G_N/(t - s) dt, HJ[0, N] = Int_0^1 (G_N - G0_N)/t dt
   (the definition of hjNum, x187c).  Each order is a pure integration of the previous one: every expansion is a series integration plus
   one constant fixed by matching.  All series in a scaled variable x on [0, 1] (coefficients O(1), decaying like 2^-m): t = a x at t = 0
   (F a power series with F(0) = Psi0; log^j t integrated in closed form), t = z + h x at regular centers on a path above the real axis
   (poles in (0,1) passed above, the convention of gEvalC and of the cached values; |h| at most half the distance to the nearest singular
   point), u = 1 - t = u0 y at t = 1 (F = Sum_k log^k(u) Phi_k(y), the constant of each order matched at the last center).  Products are
   explicit Cauchy sums (no FFT).  Returns Association {s, q, n} -> value, n = 0..Kn. *)
hjSer[def_, poles_List, Kn_Integer, prec_] := Module[{wp = prec + 40, al, lets, d, psi, lnz, NtN, n0, sing, sN, cv, cvV, dX, IfnS, R0, a, L, FS,
    Fv, Hv, path, z, Rz, h, Lz, R1, tm, um, Phi, lg, ell},
   al = def["al"]; lets = def["lets"]; d = Length[First[Values[def["Nt"]]]];
   psi = Table[N[numW[Map[Coefficient[#, eps, n] &, def["psi0"]], {}], wp], {n, 0, Kn}];
   lnz = DeleteCases[lets, 0];
   NtN = Association[Table[sg -> N[def["Nt"][sg], wp], {sg, lnz}]];
   n0 = N[Lookup[def["Nt"], Key[0], ConstantArray[0, {d, d}]], wp];
   sing = N[Union[lets, poles, {0}], wp]; sN = Association[Table[s -> N[s, wp], {s, poles}]];
   cv[x_, y_] := Table[Take[x, k] . Reverse[Take[y, k]], {k, Length[y]}];
   cvV[x_, V_] := Transpose[cv[x, #] & /@ Transpose[V]];
   dX[V_, w_] := Rest[FoldList[(#2 - #1)/w &, 0 V[[1]], V]];                       (* V/(w + x) *)
   IfnS[m_, k_, b_] := b Sum[Binomial[k, i] Log[b]^(k - i) (-1)^i i!/(m + 1)^(i + 1), {i, 0, k}];   (* Int_0^b (t/b)^m log^k t dt *)
   (* t = 0, t = a x *)
   R0 = Min[Abs[DeleteCases[sing, x_ /; x == 0]]]; a = N[Rationalize[R0/2, 10^-6], wp];
   L = Ceiling[(prec + 15)/Log10[R0/a]] + Kn + 4;
   FS = Table[0, {Kn + 1}]; FS[[1]] = Prepend[ConstantArray[0, {L - 1, d}], psi[[1]]];
   Do[Module[{rhs = Sum[dX[FS[[n]] . Transpose[NtN[sg]], N[-sg, wp]/a], {sg, lnz}] + Append[Rest[FS[[n]] . Transpose[n0]], ConstantArray[0, d]]},
      FS[[n + 1]] = Prepend[Table[rhs[[m]]/m, {m, 1, L - 1}], psi[[n + 1]]]], {n, 1, Kn}];
   Fv = Total /@ FS;
   Hv = Association[Flatten[Table[{s, nn} -> Sum[al^j/j! Module[{g = If[s === 0, Append[Rest[FS[[nn - j + 1]]], ConstantArray[0, d]], dX[FS[[nn - j + 1]], -sN[s]/a]]/a},
          Sum[g[[m + 1]] IfnS[m, j, a], {m, 0, L - 1}]], {j, 0, nn}], {s, poles}, {nn, 0, Kn}], 1]];
   (* regular centers, t = z + h x *)
   R1 = Min[Abs[DeleteCases[sing - 1, x_ /; x == 0]]];
   tm = 1 + (R1/2) N[-Cos[Pi/4] + I Sin[Pi/4], wp]; um = 1 - tm;
   path = N[{a, 35/100 + 25/100 I, 65/100 + 30/100 I, 85/100 + 20/100 I, tm}, wp];
   z = path[[1]];
   Do[While[Abs[zt - z] > 10^-(prec + 10),
      Rz = Min[Abs[sing - z]]; h = If[Abs[zt - z] <= Rz/2, zt - z, (zt - z) (Rz/2)/Abs[zt - z]];
      Lz = Ceiling[(prec + 15)/Log10[Rz/Abs[h]]] + 2;
      Module[{FSc = Table[0, {Kn + 1}], ellc, lgc},
       FSc[[1]] = Prepend[ConstantArray[0, {Lz - 1, d}], Fv[[1]]];
       Do[Module[{rhs, tmp = FSc[[n]]}, tmp[[1]] = tmp[[1]] - psi[[n]];
          rhs = Sum[dX[FSc[[n]] . Transpose[NtN[sg]], (z - N[sg, wp])/h], {sg, lnz}] + dX[tmp . Transpose[n0], z/h];
          FSc[[n + 1]] = Prepend[Table[rhs[[m]]/m, {m, 1, Lz - 1}], Fv[[n + 1]]]], {n, 1, Kn}];
       lgc = Table[If[k == 0, Log[z], (-1)^(k + 1) (h/z)^k/k], {k, 0, Lz - 1}];
       ellc = NestList[{cv[#[[1]], lgc]/(#[[2]] + 1), #[[2]] + 1} &, {Prepend[ConstantArray[0, Lz - 1], 1], 0}, Kn][[All, 1]];
       Do[Module[{Gc = Sum[al^j cvV[ellc[[j + 1]], FSc[[nn - j + 1]]], {j, 0, nn}], G0c = Sum[al^j Outer[Times, ellc[[j + 1]], psi[[nn - j + 1]]], {j, 0, nn}]},
          Do[Hv[{s, nn}] = Hv[{s, nn}] + Table[1/m, {m, Lz}] . dX[If[s === 0, Gc - G0c, Gc], (z - sN[s])/h], {s, poles}]], {nn, 0, Kn}];
       Fv = Total /@ FSc];
      z = z + h], {zt, Rest[path]}];
   (* t = 1, u = 1 - t = um y *)
   L = Ceiling[(prec + 15)/Log10[R1/Abs[um]]] + 4;
   Phi = Table[Table[ConstantArray[0, {L, d}], {k, 0, n}], {n, 0, Kn}]; Phi[[1, 1, 1]] = psi[[1]];
   Do[Module[{A, B},
      Do[A = Sum[If[sg === 1, 0, dX[Phi[[n, k + 1]] . Transpose[NtN[sg]], N[sg - 1, wp]/um]], {sg, lnz}]
           + dX[(Phi[[n, k + 1]] - If[k == 0, Prepend[ConstantArray[0, {L - 1, d}], psi[[n]]], 0]) . Transpose[n0], N[-1, wp]/um];
         B = If[MemberQ[lnz, 1], Phi[[n, k + 1]] . Transpose[NtN[1]], ConstantArray[0, {L, d}]];
         Phi[[n + 1, k + 2, 1]] = Phi[[n + 1, k + 2, 1]] + B[[1]]/(k + 1);
         Do[With[{v = A[[m + 1]] + B[[m + 2]]},
             Do[Phi[[n + 1, k - i + 1, m + 2]] = Phi[[n + 1, k - i + 1, m + 2]] + v (-1)^i k!/((k - i)! (m + 1)^(i + 1)), {i, 0, k}]], {m, 0, L - 2}],
       {k, 0, n - 1}];
      Phi[[n + 1, 1, 1]] = Phi[[n + 1, 1, 1]] + Fv[[n + 1]] - Sum[Log[um]^k Total[Phi[[n + 1, k + 1]]], {k, 0, n}]], {n, 1, Kn}];
   lg = Prepend[Table[-um^k/k, {k, 1, L - 1}], 0];
   ell = NestList[{cv[#[[1]], lg]/(#[[2]] + 1), #[[2]] + 1} &, {Prepend[ConstantArray[0, L - 1], 1], 0}, Kn][[All, 1]];
   Do[Do[Module[{Gk = Sum[al^j cvV[ell[[j + 1]], Phi[[nn - j + 1, k + 1]]], {j, 0, nn - k}],
         G0 = If[k == 0, Sum[al^j Outer[Times, ell[[j + 1]], psi[[nn - j + 1]]], {j, 0, nn}], 0]},
        Do[Hv[{s, nn}] = Hv[{s, nn}] + um Table[Sum[(-1)^i k!/(k - i)! Log[um]^(k - i)/m^(i + 1), {i, 0, k}], {m, L}] .
             Rest[FoldList[(#2 + um #1)/N[1 - s, wp] &, 0 Gk[[1]], If[s === 0, Gk - G0, Gk]]], {s, poles}]],
       {k, 0, nn}], {nn, 0, Kn}];
   Association[Flatten[Table[{s, q, nn} -> Hv[{s, nn}][[q]], {s, poles}, {q, d}, {nn, 0, Kn}], 1]]];

numW[e_, words_] := Module[{g1s = Union[Cases[e, G1[_], Infinity]], reg, vals},
   reg = Association[Table[g -> gclean[regG[g[[1]]]], {g, g1s}]];
   vals = With[{need = DeleteCases[Union[Flatten[Keys /@ Values[reg], 1]], {}]}, If[need === {}, <||>, Association[Thread[need -> gEvalC[need, hp]]]]];
   e /. Dispatch[Table[g -> Total[KeyValueMap[#2 If[#1 === {}, 1, vals[#1]] &, reg[g]]], {g, g1s}]]];

cfs = Association[Table[t -> Get[odir <> "Kfam/" <> t <> "_c166q.m"], {t, tags}]];
isHJ[k_] := MatchQ[k, G1[{"HJ", __}]];
badQ[v_] := ! NumberQ[v] || Accuracy[v] < 25;
bad = Association[Table[t -> Select[Keys[cfs[t]["G1"]], isHJ], {t, tags}]];   (* x257c: all HJ keys *)
Do[stamp[t, ": HJ keys ", Count[Keys[cfs[t]["G1"]], _?isHJ], ", without digits ", Length[bad[t]], If[bad[t] === {}, "", ", definitions " <> ToString[InputForm[Union[bad[t][[All, 1, 2]]]]]]], {t, tags}];
Do[With[{ks = Keys[cfs[t]["G1"]]}, stamp[t, ": G1 keys ", Length[ks], "; HJ ", Count[ks, _?isHJ], ", RHO ", Count[ks, G1[{"RHO", __}]], ", ROWB ", Count[ks, G1[{"ROWB", __}]], "; rho file ", FileExistsQ[odir <> "keyval/rho/" <> t <> ".m"]]], {t, tags}];
If[scanOnly, stamp["done"]; Exit[0]];
good = Association[Flatten[Table[Normal[Select[KeySelect[cfs[t]["G1"], isHJ], ! badQ[#] &]], {t, tags}]]];
fixv = <||>;
Do[Module[{keys = Union[Select[Flatten[Values[bad]], #[[1, 2]] === hid &], Select[Keys[good], #[[1, 2]] === hid &]], def, res, vv, chk},
   def = Get[odir <> "keyval/hj/" <> hid <> ".def.m"];
   res = hjSer[def, Union[keys[[All, 1, 3]]], Max[keys[[All, 1, 5]]], hp];
   vv = Table[res[{k[[1, 3]], k[[1, 4]], k[[1, 5]]}], {k, keys}];
   Do[fixv[keys[[i]]] = vv[[i]], {i, Length[keys]}];
   chk = Select[keys, KeyExistsQ[good, #] &];
   stamp[hid, " ", InputForm[def["lets"]], ": ", Length[keys], " keys by series; against ",
    Length[chk], " stored values with digits: max difference ", ScientificForm[N[Max[Append[Abs[(chk /. fixv) - (chk /. good)], 0]], 3], 3],
    ", min accuracy of the new values ", N[Min[Accuracy /@ vv], 4]];
   With[{dmax = N[Max[Append[Abs[(chk /. fixv) - (chk /. good)], 0]]]}, If[dmax > If[hid === "he0e8w5frz66l54a1yhg20ten4", hgate, gate] || Length[chk] < Length[keys],
     stamp["STOP: ", hid, " disagrees with the stored values (", ScientificForm[dmax, 3], ") or has keys without a stored value; nothing written"]; Exit[3]]];
   With[{file = odir <> "keyval/hj/" <> hid <> ".num.m"}, With[{old = If[FileExistsQ[file], Get[file], <||>]},
     Null]]],
  {hid, Union[Flatten[Values[bad]][[All, 1, 2]]]}];
Do[If[bad[t] =!= {}, Module[{cf = cfs[t], g1 = Association[Normal[cfs[t]["G1"]]], rx = If[FileExistsQ[odir <> "keyval/rho/" <> t <> ".m"], Get[odir <> "keyval/rho/" <> t <> ".m"], <||>], tab, bk, rk, nv, ch},
    Do[g1[k] = fixv[k], {k, bad[t]}];
    tab = Join[g1, Association[Normal[cf["IW"]]], Association[Normal[cf["IWB"]]]];
    bk = Select[Keys[rx], Length[#[[1]]] == 5 &]; rk = Complement[Keys[rx], bk];   (* base keys {RHO, tag, b, i, o} first *)
    nv = <||>; Do[nv[k] = N[rx[k] /. Dispatch[Normal[tab]], hp], {k, bk}]; tab = Join[tab, nv];
    Do[nv[k] = N[rx[k] /. Dispatch[Normal[tab]], hp], {k, rk}];
    ch = Table[{k, Abs[nv[k] - Lookup[g1, k, 0]]}, {k, Keys[nv]}];
    g1 = Join[g1, nv];
    stamp[t, ": ", Length[bad[t]], " HJ values replaced, ", Length[nv], " row values recomputed; min accuracy ", N[Min[Accuracy /@ Values[nv]], 4],
     ", rows below 15 digits of accuracy ", Count[Values[nv], v_ /; Accuracy[v] < 15]];
    cf["G1"] = g1; stamp[t, ": lowest precision in the G1 table now ", N[Min[Precision /@ Select[Values[g1], NumberQ]], 4], ", entries not numbers ", Count[Values[g1], _?(! NumberQ[#] &)]];
    If[! FileExistsQ[odir <> "Kfam/" <> t <> "_c166q.m.bak_hs1223"], CopyFile[odir <> "Kfam/" <> t <> "_c166q.m", odir <> "Kfam/" <> t <> "_c166q.m.bak_hs1223"]];
    Put[cf, odir <> "Kfam/" <> t <> "_c166q.m.tmp"]; RenameFile[odir <> "Kfam/" <> t <> "_c166q.m.tmp", odir <> "Kfam/" <> t <> "_c166q.m", OverwriteTarget -> True]]], {t, tags}];
stamp["done"];
