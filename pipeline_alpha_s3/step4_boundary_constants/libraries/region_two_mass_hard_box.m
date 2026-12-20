(* region_two_mass_hard_box.m (2026-12-08; notes item 188): class -1 regions whose hard part is the massless box with two adjacent light-like legs
   (two-mass hard) and the three-mass sub-triangle T_A (T_B: mirrored by x -> 1-x), numerators and dots by the one-loop IBP table (x125b).
   x125 labelling: lines L1..L4 with E12 = E23 = 0, s = E13, tau = E24, M3 = E34, M4 = E14 (E = -P^2, Euclidean normalization as triSpec).
   Canonical basis (x125b, eps-factorized): g = {eps^2 s tau Box, eps^2 sqrt(lam(s,M3,M4)) T134, E^-eps B13, B24, B34, B14}/cG, B = nB E^-eps.
   On the line T134 = T_A, sqrt(lam) = z - zb (x124 variable t), and the box row is dlog in t (letters found by partial fractions over C).
   Box = U + f2 V, f2 = (-3x - i0)^-eps; U, V words in t based at 0:
     U' = eps [bb U + aT u + Sum_(bubbles other than f2) a_j g_j],   V' = eps [(bb + dlog x) V + aT v + aF]   (bb regular at t = 0, 1).
   Boundary (one-loop residues; the identities for U at 0 and U_A, V_A at 1 are checked per line):
     V(0) = -(c0T v(0) + c0F);  U_B(1) = -(c1T u_B(1) + c1f3 2^-eps), V_B(1) = -c1T v_B(1), U_A(1) = reg U(1) - U_B(1), V_A(1) = reg V(1) - V_B(1).
   The hard region of the box at s -> 0 is O(s):  s(0) = 0 -> U(0) = 0;  s(1) = 0 -> U_A(1) + f2(1) V_A(1) = 0 fixes U(0) order by order.
   Also: apartT over C (an irreducible quadratic denominator was mishandled by the rational apartT), t3Series with general endpoint data.
   Load after region_three_mass_triangle.m;  needs odir and bubble_box_reduction.m. *)
Block[{s, tau, M3, M4, e}, Get[odir <> "bubble_box_reduction.m"];
  b2RedT = Map[Together[# /. {s -> b2S, tau -> b2T, M3 -> b2M3, M4 -> b2M4, e -> eps}] &, b2RedT];
  b2RowL = Together[(Lookup[b2Row, {s, tau, M3, M4}] /. Power[l_, p_] /; (p === 1/2 || p === -1/2) && ! FreeQ[l, s] :> b2SQ^(2 p)) /.
      {s -> b2S, tau -> b2T, M3 -> b2M3, M4 -> b2M4}]];
If[! FreeQ[b2RowL, Power[_, 1/2] | Power[_, -1/2]], Print["x126: radical left in the box row"]; Exit[7]];
(* partial fractions over C *)
If[! ValueQ[b2ApartSaved], DownValues[apartT0] = DownValues[apartT] /. apartT -> apartT0; b2ApartSaved = True];
b2canL[r_] := If[NumericQ[r], With[{q = RootReduce[r]}, If[FreeQ[q, Root], q, Expand[ToRadicals[q]]]], r];
apartC[tg_] := Module[{num = Numerator[tg], den = Denominator[tg], q, r, out = {}, lc, rts},
   {q, r} = PolynomialQuotientRemainder[num, den, x]; q = Expand[q];
   If[q =!= 0, out = Table[{"poly", Coefficient[q, x, m], m}, {m, 0, Exponent[q, x]}]];
   If[r =!= 0, lc = Coefficient[den, x, Exponent[den, x]];
    rts = Flatten[Table[{b2canL[#], f[[2]]} & /@ (x /. Solve[f[[1]] == 0, x]), {f, Select[FactorList[den], ! FreeQ[#[[1]], x] &]}], 1];
    Do[With[{rt = rr[[1]], m = rr[[2]]}, With[{h = r/(lc Times @@ ((x - #[[1]])^#[[2]] & /@ DeleteCases[rts, rr]))},
       Do[With[{c = b2canL[Together[(D[h, {x, m - j}] /. x -> rt)/(m - j)!]]}, If[c =!= 0, AppendTo[out, {"pole", c, rt, j}]]], {j, m}]]], {rr, rts}]];
   out];
apartT[rho_] := With[{tg = Together[rho]}, If[AllTrue[Select[FactorList[Denominator[tg]], ! FreeQ[#[[1]], x] &], Exponent[#[[1]], x] == 1 &],
    apartT0[rho], apartC[tg]]];
(* t3Series with endpoint data by key: "u", "v" (x124) or "b2U_id", "b2V_id" (box) *)
t3Hw[key_, k_] := Which[key === "u", t3u[k], key === "v", t3v[k], True, b2Word[key, k]];
t3H0g[key_, k_] := If[key === "u" || key === "v", t3H0[key, k], b2End[key, "0", k]];
t3HAg[key_, k_] := Which[key === "u", If[k == 0, 1, 0], key === "v", If[k == 0, -1, 0], True, b2End[key, "A", k]];
t3HBg[key_, k_] := If[key === "u" || key === "v", t3HB1[key, k], b2End[key, "B", k]];
(* endpoint jets of H: "T0", "T1" (value, first Taylor coefficient at t = 0), "A0", "A1", "B0", "B1" (H_A, H_A', H_B, H_B' at t = 1), eps-order k.
   From H' = eps [alpha H + Sum_j beta_j S_j]: F1 = eps [r F1 + reg(alpha) F0 + Sum_j (res(beta_j) S_j1 + reg(beta_j) S_j0)], r -> r + 1 for the B part. *)
b2rg0[f_] := Total[KeyValueMap[If[#1 === 0, 0, -#2/#1] &, f]]; b2rg1[f_] := Total[KeyValueMap[If[#1 === 1, 0, #2/(1 - #1)] &, f]];
b2r0[f_] := Lookup[f, 0, 0]; b2r1[f_] := Lookup[f, 1, 0];
jet["one", w_, k_] := If[MemberQ[{"T0", "A0"}, w] && k == 0, 1, 0];
jet["f3", w_, k_] := Switch[w, "T0", Log[2]^k/k!, "T1", If[k == 0, 0, (1/7) Log[2]^(k - 1)/(k - 1)!], "A0" | "A1", 0,
    "B0", (-Log[2])^k/k!, "B1", If[k == 0, 0, -(21/8) (-Log[2])^(k - 1)/(k - 1)!]];
jet[{"c", c_}, w_, k_] := If[MemberQ[{"T0", "A0"}, w], b2cL[c]^k/k!, 0];
jet[{"lin", E_}, w_, k_] := With[{e0 = E /. x -> 0, e1 = E /. x -> 1, t1 = Coefficient[E, x]}, Switch[w, "T0", b2cL[e0]^k/k!,
    "T1", If[k == 0, 0, -(t1/(7 e0)) b2cL[e0]^(k - 1)/(k - 1)!], "A0", b2cL[e1]^k/k!, "A1", If[k == 0, 0, -(4 t1/e1) b2cL[e1]^(k - 1)/(k - 1)!], _, 0]];
fnData["u"] = {t3F["44"], {{t3F["41"], "one"}, {t3F["43"], "f3"}}}; fnData["v"] = {t3F["v"], {{t3F["42"], "one"}}};
fnData[key_String] := fnData[key] = With[{q = b2Split[key]}, With[{d = b2D[q[[1]]]},
     If[q[[2]] === "U", {d["bb"], Prepend[d["src"], {d["aT"], "u"}]}, {d["bbV"], {{d["aT"], "v"}, {d["aF"], "one"}}}]]];
jet[key_String, w_, k_] := jet[key, w, k] = Switch[w, "T0", t3H0g[key, k], "A0", t3HAg[key, k], "B0", t3HBg[key, k],
    _, If[k == 0, 0, With[{fd = fnData[key], w0 = StringTake[w, 1] <> "0"}, With[{r = If[w === "T1", b2r0, b2r1], g = If[w === "T1", b2rg0, b2rg1]},
       Together[(r[fd[[1]]] + If[w === "B1", 1, 0]) jet[key, w, k - 1] + g[fd[[1]]] jet[key, w0, k - 1] +
         Total[(r[#[[1]]] jet[#[[2]], w, k - 1] + g[#[[1]]] jet[#[[2]], w0, k - 1]) & /@ fd[[2]]]]]]]];
(* Int_0^1 t^(a + al eps) (1-t)^(b + be eps) rho Prod (1 - t/s)^(g eps) H, a, b >= -2: subtraction P(t) + (1-t)^-eps Q(t) (Hermite at both ends) *)
t3Series[a_Integer, al_, b_Integer, be_, rho_, facs_List, key_String, K_Integer] := Module[{na = Max[0, -a], nb = Max[0, -b], Kx = K + 2,
    pf, ser, js, pv, hz, h1, hA, hA1, hB, hB1, qv, n, M, rhs, pv2, Pt, Qt, bet, res, Lx, Ls, L1, Hs, Ps, Qs, Xh, Xp, remH, remP, pcs, ih},
   If[a < -2 || b < -2, Throw["t3Series: endpoint power below -2"]];
   If[(na > 0 && al === 0) || (nb > 0 && (be === 0 || be === 1)), Throw["t3Series: unregulated endpoint"]];
   ser[ex_] := Normal[Series[ex, {eps, 0, Kx}]];
   pf = rho Product[(1 - x/f[[1]])^(f[[2]] eps), {f, facs}];
   js[w_] := Sum[eps^k jet[key, w, k], {k, 0, K + 1}];
   pv[t0_, d_] := ser[D[pf, {x, d}] /. x -> t0];
   hz = If[na > 0, ser[pv[0, 0] js["T0"]], 0]; h1 = If[na > 1, ser[pv[0, 1] js["T0"] + pv[0, 0] js["T1"]], 0];
   hA = If[nb > 0, ser[pv[1, 0] js["A0"]], 0]; hA1 = If[nb > 1, ser[pv[1, 1] js["A0"] + pv[1, 0] js["A1"]], 0];
   hB = If[nb > 0, ser[pv[1, 0] js["B0"]], 0]; hB1 = If[nb > 1, ser[pv[1, 1] js["B0"] + pv[1, 0] js["B1"]], 0];
   qv = Take[{hB, -hB1}, nb]; n = na + nb;
   Qt = Sum[qv[[j + 1]] (1 - x)^j, {j, 0, nb - 1}];
   If[n == 0, Pt = 0, Module[{pc = Array[pcf, n, 0], P0, cnd = {}},
      P0 = Sum[pc[[j + 1]] x^j, {j, 0, n - 1}];
      If[nb > 0, AppendTo[cnd, (P0 /. x -> 1) == hA]]; If[nb > 1, AppendTo[cnd, (D[P0, x] /. x -> 1) == hA1]];
      If[na > 0, AppendTo[cnd, (P0 /. x -> 0) + (Qt /. x -> 0) == hz]];
      If[na > 1, AppendTo[cnd, (D[P0, x] /. x -> 0) + eps (Qt /. x -> 0) + (D[Qt, x] /. x -> 0) == h1]];
      {M, rhs} = CoefficientArrays[cnd, pc]; pv2 = LinearSolve[Normal[rhs], -Normal[M]];
      Pt = Expand[ser[P0 /. Thread[pc -> pv2]]]]];
   bet = Expand[ser[Sum[Coefficient[Pt, x, j] Beta[a + 1 + j + al eps, b + 1 + be eps], {j, 0, Max[0, n - 1]}] +
       Sum[qv[[j + 1]] Beta[a + 1 + al eps, b + j + 1 + (be - 1) eps], {j, 0, nb - 1}]]];
   res = Table[<|{} -> Coefficient[bet, eps, k]|>, {k, -2, K}];
   Lx = Select[<|{0} -> al, {1} -> be|>, # =!= 0 &]; Ls = Merge[Table[{f[[1]]} -> f[[2]], {f, facs}], Total]; L1 = <|{1} -> -1|>;
   Hs = Table[t3Hw[key, k], {k, 0, K}];
   Ps = Table[Expand[Coefficient[Pt, eps, k]], {k, 0, K}]; Qs = Table[Expand[Coefficient[ser[Qt], eps, k]], {k, 0, K}];
   Xh = Table[Merge[Join[{<||>}, Table[gmul[expLb[Ls, i], Hs[[j - i + 1]]], {i, 0, j}]], Total], {j, 0, K}];
   Xp = Table[Merge[Join[{<|{} -> -Ps[[j + 1]]|>}, Table[(-Qs[[j - i + 1]] #) & /@ expLb[L1, i], {i, 0, j}]], Total], {j, 0, K}];
   pcs = DeleteCases[apartT[x^a (1 - x)^b rho], {"poly", 0, _}];
   ih[w_, c_] := Merge[Join[{<||>}, (c #) & /@ (intT[#, w] & /@ pcs)], Total];
   Do[remH = gclean[Merge[Join[{<||>}, Table[gmul[expLb[Lx, i], Xh[[k - i + 1]]], {i, 0, k}]], Total]];
    remP = gclean[Merge[Join[{<||>}, Table[gmul[expLb[Lx, i], Xp[[k - i + 1]]], {i, 0, k}]], Total]];
    res[[k + 3]] = Merge[{res[[k + 3]], Merge[Join[{<||>}, KeyValueMap[ih, remH]], Total],
       Merge[Join[{<||>}, KeyValueMap[Function[{w, c}, intW[x^a (1 - x)^b c, w]], remP]], Total]}, Total], {k, 0, K}];
   Table[gclean[Merge[Join[{<||>}, KeyValueMap[<|t3can[#1] -> #2|> &, r]], Total]], {r, res}]];
(* tri3Spec (x124): allow endpoint powers down to -2 *)
With[{dv = DownValues[tri3Spec]}, If[Count[dv, HoldPattern[Min[tm[[1]], tm[[3]]] < -1], Infinity] != 1, Print["x126: tri3Spec patch failed"]; Exit[7]];
  DownValues[tri3Spec] = dv /. HoldPattern[Min[tm[[1]], tm[[3]]] < -1] :> Min[tm[[1]], tm[[3]]] < -2];
(* bubble E(x) on the line: "f2" (-3x), "f3" ((1-x)/2), {"c", c}, {"lin", E} (linear, no zero on [0,1]) *)
b2cpw[c_] := If[c > 0, c^-eps, (-c)^-eps Exp[I Pi eps]];
b2cL[c_] := If[c > 0, -Log[c], -Log[-c] + I Pi];          (* b2cpw = exp(eps b2cL) *)
b2Kind[E_] := Which[Expand[E + 3 x] === 0, "f2", Expand[E - 1/2 + x/2] === 0, "f3", FreeQ[E, x] && E =!= 0, {"c", E},
   PolynomialQ[E, x] && Exponent[E, x] == 1 && (E /. x -> 0) (E /. x -> 1) > 0, {"lin", E}, True, $Failed];
b2linL[E_] := Merge[Join[{{7/5} -> 1}, ({b2canL[#]} -> -1) & /@ (x /. Solve[Numerator[Together[E /. x -> x (1 + x)/(7 - 5 x)]] == 0, x])], Total];
b2BW["f3", k_] := t3f3[k];
b2BW[{"c", c_}, k_] := <|{} -> b2cL[c]^k/k!|>;
b2BW[{"lin", E_}, k_] := b2BW[{"lin", E}, k] = gclean[Merge[Join[{<||>}, Table[(b2cL[E /. x -> 0]^i/i!) # & /@ expLb[b2linL[E], k - i], {i, 0, k}]], Total]];
b2g0[kd_] := Switch[kd, "f3", 2^eps, {"c", _}, b2cpw[kd[[2]]], {"lin", _}, b2cpw[kd[[2]] /. x -> 0]];
b2g1A[kd_] := Switch[kd, "f3", 0, {"c", _}, b2cpw[kd[[2]]], {"lin", _}, b2cpw[kd[[2]] /. x -> 1]];
(* line data *)
b2Lines = <||>;
b2Line[k4_List] := If[KeyExistsQ[b2Lines, k4], b2Lines[k4], b2Lines[k4] = b2MkLine[k4]];
b2dlog[c_] := With[{p = apartC[Together[c]]}, If[AllTrue[p, #[[1]] === "pole" && #[[4]] == 1 &], Association[(#[[3]] -> #[[2]]) & /@ p], $Failed]];
b2zchk[ex_] := Simplify[Normal[Series[ex, {eps, 0, 6}]]] === 0;
b2MkLine[{sx_, tx_, m3x_, m4x_}] := Module[{xt = x (1 + x)/(7 - 5 x), sqt = (7 + 14 x - 5 x^2)/(2 (7 - 5 x)), Es = {sx, tx, m3x, m4x}, A, fm, kd, id,
    bb, aT, src = {}, aF = <||>, r0, r1, c0T, c1T, c0F = 0, c1F = 0, c1f3 = 0, ch0, ch1U, ch1V, sZ},
   If[Together[(((b2S^2 + b2M3^2 + b2M4^2 - 2 b2S b2M3 - 2 b2S b2M4 - 2 b2M3 b2M4) /. {b2S -> sx, b2M3 -> m3x, b2M4 -> m4x}) /. x -> xt) - sqt^2] =!= 0,
    Return["sqrt(lambda) is not z - zb on the line", Module]];
   A = Together[((Sum[b2RowL[[i]] D[Es[[i]], x], {i, 4}] /. {b2S -> sx, b2T -> tx, b2M3 -> m3x, b2M4 -> m4x}) /. x -> xt /. b2SQ -> sqt) D[xt, x]];
   fm = b2dlog /@ A;
   If[MemberQ[fm, $Failed], Return["box row not dlog on the line", Module]];
   kd = b2Kind /@ Es;
   If[MemberQ[kd, $Failed], Return["bubble mass of unknown kind " <> ToString[Es], Module]];
   r0[f_] := Lookup[f, 0, 0]; r1[f_] := Lookup[f, 1, 0];
   bb = fm[[1]]; aT = fm[[2]];
   If[r0[bb] =!= 0 || r1[bb] =!= 0, Return["box diagonal singular at an endpoint", Module]];
   Do[If[kd[[j]] === "f2", aF = Merge[{aF, fm[[j + 2]]}, Total], AppendTo[src, {fm[[j + 2]], kd[[j]]}]], {j, 4}];
   c0T = r0[aT]; c1T = r1[aT]; c0F = r0[aF]; c1F = r1[aF];
   c1f3 = Total[r1[#[[1]]] & /@ Select[src, #[[2]] === "f3" &]];
   ch0 = c0T (1 - 2^eps) + Total[r0[#[[1]]] b2g0[#[[2]]] & /@ src];
   ch1U = c1T + Total[r1[#[[1]]] b2g1A[#[[2]]] & /@ src];
   ch1V = -c1T + c1F;
   If[! (b2zchk[ch0] && b2zchk[ch1U] && b2zchk[ch1V]), Return["residue identities fail: " <> ToString[InputForm[{ch0, ch1U, ch1V}]], Module]];
   sZ = Which[(sx /. x -> 0) === 0, 0, (sx /. x -> 1) === 0, 1, True, Return["s does not vanish at an endpoint", Module]];
   id = Length[b2D] + 1;
   b2D[id] = <|"bb" -> bb, "bbV" -> Select[Merge[{bb, <|0 -> 1, -1 -> 1, 7/5 -> -1|>}, Total], # =!= 0 &], "aT" -> aT, "aF" -> aF, "src" -> src,
     "c0T" -> c0T, "c0F" -> c0F, "c1T" -> c1T, "c1f3" -> c1f3, "sZero" -> sZ, "line" -> {sx, tx, m3x, m4x}|>;
   Print["x126: box line ", id, " (s, tau, M3, M4) = ", InputForm[{sx, tx, m3x, m4x}], ", s -> 0 at t = ", sZ, ", c0T c0F c1T c1f3 = ", {c0T, c0F, c1T, c1f3}];
   id];
b2D = <||>;
(* words and endpoint data *)
b2Wnc[id_, k_] := b2Wnc[id, k] = If[k == 0, <||>, With[{d = b2D[id]}, gclean[aggr[Join[t3pre[d["bb"], b2W[id, "U", k - 1]], t3pre[d["aT"], t3u[k - 1]],
        Flatten[t3pre[#[[1]], b2BW[#[[2]], k - 1]] & /@ d["src"]]]]]]];
b2U0[id_, k_] := b2U0[id, k] = If[b2D[id]["sZero"] === 0, 0,
    Together[b2EndUB[id, k] - t3reg[b2Wnc[id, k]] - Sum[((I Pi - Log[3])^i/i!) b2EndVA[id, k - i], {i, 0, k}]]];
b2W[id_, "U", k_] := b2W[id, "U", k] = With[{r = gclean[Merge[{b2Wnc[id, k], <|{} -> b2U0[id, k]|>}, Total]]},
    If[KeyExistsQ[r, {0}], Print["x126: log t left in box U, line ", id, ", order ", k]; Exit[7]]; r];
b2V0[id_, k_] := -(b2D[id]["c0T"] t3V0[k] + If[k == 0, b2D[id]["c0F"], 0]);
b2W[id_, "V", k_] := b2W[id, "V", k] = With[{d = b2D[id]}, With[{r = gclean[aggr[Join[{{} -> b2V0[id, k]}, If[k == 0, {},
          Join[t3pre[d["bbV"], b2W[id, "V", k - 1]], t3pre[d["aT"], t3v[k - 1]], If[k == 1, t3pre[d["aF"], <|{} -> 1|>], {}]]]]]]},
     If[KeyExistsQ[r, {0}], Print["x126: log t left in box V, line ", id, ", order ", k]; Exit[7]]; r]];
b2EndUB[id_, k_] := -(b2D[id]["c1T"] t3HB1["u", k] + b2D[id]["c1f3"] (-Log[2])^k/k!);
b2EndVB[id_, k_] := -b2D[id]["c1T"] t3HB1["v", k];
b2EndUA[id_, k_] := t3reg[b2W[id, "U", k]] - b2EndUB[id, k];
b2EndVA[id_, k_] := t3reg[b2W[id, "V", k]] - b2EndVB[id, k];
b2Split[key_] := With[{p = StringSplit[key, "_"]}, {ToExpression[p[[2]]], StringTake[p[[1]], -1]}];
b2Word[key_, k_] := With[{q = b2Split[key]}, b2W[q[[1]], q[[2]], k]];
b2End[key_, w_, k_] := With[{q = b2Split[key]}, Switch[{q[[2]], w}, {"U", "0"}, b2U0[q[[1]], k], {"V", "0"}, b2V0[q[[1]], k],
    {"U", "A"}, b2EndUA[q[[1]], k], {"V", "A"}, b2EndVA[q[[1]], k], {"U", "B"}, b2EndUB[q[[1]], k], {"V", "B"}, b2EndVB[q[[1]], k]]];
(* region spec *)
b2mfacs[f1_, f2_] := KeyValueMap[{#1, #2} &, Select[Merge[(#[[1]] -> #[[2]]) & /@ Join[f1, f2], Total], # =!= 0 &]];
b2BubM[E_] := With[{kd = b2Kind[E], nB = Gamma[eps] Gamma[1 - eps]^2/Gamma[2 - 2 eps]}, Switch[kd,
    "f2", {nB Exp[I Pi eps] 3^-eps, -1, 0, "1", 1, False, {}}, "f3", {nB 2^eps, 0, -1, "1", 1, False, {}},
    {"c", _}, {nB b2cpw[kd[[2]]], 0, 0, "1", 1, False, {}},
    {"lin", _}, {nB b2cpw[E /. x -> 0], 0, 0, "1", 1, False, KeyValueMap[{#1[[1]], #2} &, b2linL[E]]}]];
box3Spec[idx_, iA_, iB_, hd_, tr_] := Module[{aA = idx[[iA]], aB = idx[[iB]], E4, tri, mir, lab = None, sx, tx, m3x, m4x, aB4, cf, id,
    ea, eb, R = 1, pre, okb = True, cG = Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps], ph = Exp[I Pi eps] 3^-eps, mst, cfi, terms = {},
    TA = Sort[Expand[{1, -3 x, 1/2 - x/2}]], TB = Sort[Expand[{1, -3 + 3 x, x/2}]]},
   E4 = Table[If[i == j, 0, Expand[-sq[hd[[i, 1]] - hd[[j, 1]], 0] + (-sq[hd[[i, 1]] - hd[[j, 1]], -(hd[[i, 2]] - hd[[j, 2]])] + sq[hd[[i, 1]] - hd[[j, 1]], 0]) x]],
     {i, 4}, {j, 4}];
   tri[p_] := Sort[Expand[{E4[[p[[1]], p[[2]]]], E4[[p[[2]], p[[3]]]], E4[[p[[1]], p[[3]]]]}]];
   mir = Which[AnyTrue[Subsets[Range[4], {3}], tri[#] === TA &], False, AnyTrue[Subsets[Range[4], {3}], tri[#] === TB &], True,
     True, AppendTo[whyNone, "class -1 box: no T_A/T_B sub-triangle"]; Return[Null, Module]];
   If[mir, E4 = Expand[E4 /. x -> 1 - x]];
   Do[If[lab === None && E4[[p[[1]], p[[2]]]] === 0 && E4[[p[[2]], p[[3]]]] === 0 && tri[{p[[1]], p[[3]], p[[4]]}] === TA, lab = p], {p, Permutations[Range[4]]}];
   If[lab === None, AppendTo[whyNone, "class -1 box: not two-mass-hard around T_A"]; Return[Null, Module]];
   {sx, tx, m3x, m4x} = {E4[[lab[[1]], lab[[3]]]], E4[[lab[[2]], lab[[4]]]], E4[[lab[[3]], lab[[4]]]], E4[[lab[[1]], lab[[4]]]]};
   aB4 = hd[[lab, 3]];
   cf = Lookup[b2RedT, Key[aB4], None];
   If[cf === None, AppendTo[whyNone, "class -1 box: indices " <> ToString[aB4] <> " outside the IBP table"]; Return[Null, Module]];
   id = b2Line[{sx, tx, m3x, m4x}];
   If[! IntegerQ[id], AppendTo[whyNone, "class -1 box: " <> ToString[id]]; Return[Null, Module]];
   ea = 1 - aA; eb = 1 - aB; If[mir, {ea, eb} = {eb, ea}];
   pre = (-1)^Total[idx] Gamma[aA + aB - 2 + eps]/(Gamma[aA] Gamma[aB]);
   Do[With[{e0m = -sq[t[[1]], 0], e1m = -sq[t[[1]], -t[[2]]] + sq[t[[1]], 0]}, With[{e0 = If[mir, e0m + e1m, e0m], e1 = If[mir, -e1m, e1m]},
      With[{r = specLin[e0, e1, -t[[3]]]}, If[(e0 == 0 && e1 == 0) || (t[[3]] > 0 && e0 (e0 + e1) < 0), okb = False];
       ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]]]]], {t, tr}];
   If[! okb, AppendTo[whyNone, "class -1 box: tree vanishes inside (0,1)"]; Return[Null, Module]];
   cf = Together[cf /. {b2S -> sx, b2T -> tx, b2M3 -> m3x, b2M4 -> m4x}];
   (* {constant, x-exponent shift, (1-x)-exponent shift, key, extra x factor, isT, extra t-facs} *)
   mst = Join[{{cG/eps^2, 0, 0, "b2U_" <> ToString[id], 1/(sx tx), False, {}}, {cG/eps^2 ph, -1, 0, "b2V_" <> ToString[id], 1/(sx tx), False, {}},
      {cG/eps^2, 0, 0, "u", 1, True, {}}, {cG/eps^2 ph, -1, 0, "v", 1, True, {}}}, b2BubM /@ {sx, tx, m3x, m4x}];
   cfi = cf[[{1, 1, 2, 2, 3, 4, 5, 6}]];
   Do[If[cfi[[i]] =!= 0, Do[With[{tm = t3term[ea, -1 + mst[[i, 2]], eb, -1 + mst[[i, 3]], q[[2]] R, mst[[i, 6]]]},
        If[mst[[i, 4]] =!= "1" && Min[tm[[1]], tm[[3]]] < -2, AppendTo[whyNone, "class -1 box: endpoint power below -2 " <> ToString[{mst[[i, 4]], tm[[1]], tm[[2]], tm[[3]], tm[[4]], ea, eb, aB4}]]; Return[Null, Module]];
        With[{fc = b2mfacs[tm[[6]], mst[[i, 7]]]},
         AppendTo[terms, {pre mst[[i, 1]] q[[1]] tm[[7]], If[mst[[i, 4]] === "1", Append[Take[tm, 5], fc], Join[{"t3"}, Take[tm, 5], {fc, mst[[i, 4]]}]]}]]],
       {q, t3split[cfi[[i]] mst[[i, 5]]]}]], {i, 8}];
   <|"cls" -> "-1", "aexp" -> 2 - eps - aA - aB, "terms" -> terms, "box2mh" -> {id, mir}|>];
