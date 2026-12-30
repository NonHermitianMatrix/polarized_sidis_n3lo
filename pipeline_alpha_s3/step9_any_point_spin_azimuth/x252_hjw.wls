(* x252_hjw (2026-12-14, notes item 243(b)): the transport coefficients HJ of x186c_holo.m in closed form.  For the chain and twist of
   a definition keyval/hj/<hid>.def.m (Nt_s, al, psi0) and a pole s != 1 (holoC eliminates s = 1):
     HJ[s, q, n] = Sum_(j + k + d = n) (-al)^j Sum_(|w| = k) G(0^j, s', w; 1) (Nt_w1 ... Nt_wk psi0_d)_q,   s' = s (s != 0), s' = 0 and k >= 1 (s = 0),
   the word sum of J_s in x186c (2) without its endpoint terms (holoC's HJ is exactly that convergent part).  The words have a non-zero last
   letter (N_0 psi0 = 0) and no leading 1, so they are convergent GPLs at 1 with the letters of the chain and the pole s.
   Keys: every G1[{"HJ", hid, s, q, n}] of the stored word tables keyval/g1tab.  Output keyval/hjw/<hid>.m: Association key -> Association
   word -> exact coefficient.  Check (option chk=<m>): m keys per definition evaluated from the words (gEvalC of x200j, psi0 words by
   regG + gEvalC) against the stored numbers (hjNum, ~20 digits). *)
$HistoryLength = 0; $MaxExtraPrecision = 4000; t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
odir = "/path/to/workdir/detector_test/nnlo/"; args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
nchk = With[{q = Select[args, StringStartsQ[#, "chk="] &]}, If[q === {}, 0, ToExpression[StringDrop[q[[1]], 4]]]];
If[! DirectoryQ[odir <> "keyval/hjw"], CreateDirectory[odir <> "keyval/hjw"]];
(* gEvalC copied unchanged from x200j_transport.wls *)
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
(* HJ keys and stored values from the word tables *)
hjTab = Association[Flatten[Table[Normal[KeySelect[Get[f], MatchQ[#, G1[{"HJ", __}]] &]], {f, FileNames["*.m", odir <> "keyval/g1tab"]}]]];
stamp["HJ keys in the stored tables: ", Length[hjTab], "; definitions ", Length[Union[Keys[hjTab][[All, 1, 2]]]]];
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
(* check: word values against the stored numbers *)
Get[odir <> "gpl_intc.m"]; Get[odir <> "gpl2.m"];
numW[e_, words_] := Module[{g1s = Union[Cases[e, G1[_], Infinity]], reg, vals},
   reg = Association[Table[g -> gclean[regG[g[[1]]]], {g, g1s}]];
   vals = With[{need = DeleteCases[Union[Flatten[Keys /@ Values[reg], 1]], {}]}, If[need === {}, <||>, Association[Thread[need -> gEvalC[need, 25]]]]];
   e /. Dispatch[Table[g -> Total[KeyValueMap[#2 If[#1 === {}, 1, vals[#1]] &, reg[g]]], {g, g1s}]]];
Do[Module[{def = Get[f], hid = StringReplace[FileNameTake[f], ".def.m" -> ""], keys, res, nw},
   keys = Select[Keys[hjTab], #[[1, 2]] === hid &];
   If[keys === {}, Continue[]];
   res = hjWords[def, keys]; nw = Length[Union[Flatten[Keys /@ Values[res], 1]]];
   Put[res, odir <> "keyval/hjw/" <> hid <> ".m"];
   stamp[hid, " (", InputForm[def["tag"]], ", dim ", Length[def["psi0"]], ", letters ", InputForm[def["lets"]], "): ", Length[keys], " keys, ", nw,
    " distinct words, max words per key ", Max[Length /@ Values[res]]];
   If[nchk > 0, Do[With[{key = kk, ex = Total[KeyValueMap[#2 G1[#1] &, res[kk]]]}, With[{v = numW[ex, {}]},
       stamp["   check ", InputForm[key], ": words ", Length[res[key]], ", closed form ", N[v, 15], ", stored ", N[hjTab[key], 15], ", difference ",
        ScientificForm[N[Abs[v - hjTab[key]], 3], 3]]]], {kk, Take[SortBy[keys, #[[1, 5]] &], UpTo[nchk]]}]]],
  {f, FileNames["*.def.m", odir <> "keyval/hj"]}];
stamp["done"];
