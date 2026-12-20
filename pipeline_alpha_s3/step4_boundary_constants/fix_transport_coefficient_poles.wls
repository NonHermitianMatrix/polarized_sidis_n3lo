(* x257b_hjfix (2026-12-17, notes item 244(ag)) = x257_hjfix for step-4 files without row placeholders too (keyval/rho/<tag>.m absent:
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
odir = "/u/scratch/r/rushil/detector_test/nnlo/"; args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
scanOnly = MemberQ[args, "scan"]; tags = DeleteCases[args, "scan"];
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
Get[odir <> "eps_expansion_one_fold_endpoints.m"]; Get[odir <> "eps_expansion_two_fold.m"];
numW[e_, words_] := Module[{g1s = Union[Cases[e, G1[_], Infinity]], reg, vals},
   reg = Association[Table[g -> gclean[regG[g[[1]]]], {g, g1s}]];
   vals = With[{need = DeleteCases[Union[Flatten[Keys /@ Values[reg], 1]], {}]}, If[need === {}, <||>, Association[Thread[need -> gEvalC[need, 45]]]]];
   e /. Dispatch[Table[g -> Total[KeyValueMap[#2 If[#1 === {}, 1, vals[#1]] &, reg[g]]], {g, g1s}]]];

cfs = Association[Table[t -> Get[odir <> "Kfam/" <> t <> "_c166q.m"], {t, tags}]];
isHJ[k_] := MatchQ[k, G1[{"HJ", __}]];
badQ[v_] := ! NumberQ[v] || Accuracy[v] < 25;
bad = Association[Table[t -> Select[Keys[cfs[t]["G1"]], isHJ[#] && badQ[cfs[t]["G1"][#]] &], {t, tags}]];
Do[stamp[t, ": HJ keys ", Count[Keys[cfs[t]["G1"]], _?isHJ], ", without digits ", Length[bad[t]], If[bad[t] === {}, "", ", definitions " <> ToString[InputForm[Union[bad[t][[All, 1, 2]]]]]]], {t, tags}];
If[scanOnly || Total[Length /@ Values[bad]] == 0, stamp["done"]; Exit[0]];
good = Association[Flatten[Table[Normal[Select[KeySelect[cfs[t]["G1"], isHJ], ! badQ[#] &]], {t, tags}]]];
fixv = <||>;
Do[Module[{keys = Union[Select[Flatten[Values[bad]], #[[1, 2]] === hid &], Select[Keys[good], #[[1, 2]] === hid &]], def, res, vv, chk},
   def = Get[odir <> "keyval/hj/" <> hid <> ".def.m"];
   res = hjWords[def, keys];
   vv = numW[Table[Total[KeyValueMap[#2 G1[#1] &, res[k]]], {k, keys}], {}];
   Do[fixv[keys[[i]]] = vv[[i]], {i, Length[keys]}];
   chk = Select[keys, KeyExistsQ[good, #] &];
   stamp[hid, " ", InputForm[def["lets"]], ": ", Length[keys], " keys in closed form, ", Length[Union[Flatten[Keys /@ Values[res], 1]]], " words; against ",
    Length[chk], " stored values with digits: max difference ", ScientificForm[N[Max[Append[Abs[(chk /. fixv) - (chk /. good)], 0]], 3], 3],
    ", min accuracy of the new values ", N[Min[Accuracy /@ vv], 4]];
   With[{file = odir <> "keyval/hj/" <> hid <> ".num.m"}, With[{old = If[FileExistsQ[file], Get[file], <||>]},
     Put[Join[old, Association[Table[Rest[Rest[k[[1]]]] -> fixv[k], {k, keys}]]], file <> ".tmp"]; RenameFile[file <> ".tmp", file, OverwriteTarget -> True]]]],
  {hid, Union[Flatten[Values[bad]][[All, 1, 2]]]}];
Do[If[bad[t] =!= {}, Module[{cf = cfs[t], g1 = Association[Normal[cfs[t]["G1"]]], rx = If[FileExistsQ[odir <> "keyval/rho/" <> t <> ".m"], Get[odir <> "keyval/rho/" <> t <> ".m"], <||>], tab, bk, rk, nv, ch},
    Do[g1[k] = fixv[k], {k, bad[t]}];
    tab = Join[g1, Association[Normal[cf["IW"]]], Association[Normal[cf["IWB"]]]];
    bk = Select[Keys[rx], Length[#[[1]]] == 5 &]; rk = Complement[Keys[rx], bk];   (* base keys {RHO, tag, b, i, o} first *)
    nv = <||>; Do[nv[k] = N[rx[k] /. Dispatch[Normal[tab]], 40], {k, bk}]; tab = Join[tab, nv];
    Do[nv[k] = N[rx[k] /. Dispatch[Normal[tab]], 40], {k, rk}];
    ch = Table[{k, Abs[nv[k] - Lookup[g1, k, 0]]}, {k, Keys[nv]}];
    g1 = Join[g1, nv];
    stamp[t, ": ", Length[bad[t]], " HJ values replaced, ", Length[nv], " row values recomputed; min accuracy ", N[Min[Accuracy /@ Values[nv]], 4],
     ", rows below 15 digits of accuracy ", Count[Values[nv], v_ /; Accuracy[v] < 15]];
    cf["G1"] = g1;
    CopyFile[odir <> "Kfam/" <> t <> "_c166q.m", odir <> "Kfam/" <> t <> "_c166q.m.bak_hj1217", OverwriteTarget -> True];
    Put[cf, odir <> "Kfam/" <> t <> "_c166q.m.tmp"]; RenameFile[odir <> "Kfam/" <> t <> "_c166q.m.tmp", odir <> "Kfam/" <> t <> "_c166q.m", OverwriteTarget -> True]]], {t, tags}];
stamp["done"];
