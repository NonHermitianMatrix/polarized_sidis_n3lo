(* region_ray_lines_sign_fix.m (2026-12-15, notes item 244(u)) = x165b with the sign of the constant offsets fixed.  The hard lines are
   b' + C.v + al x X (b' = -b of x109b, where a line is b - al x X - C.v); the non-ray line (EV) and the numerator use this form, so a ray
   line with C = cX sits at offset -1 (cX.v = -p-q+k = -X), with C = -cX at +1.  x165b had +1 / -1: wrong tents for every ray pair
   (F42 m73 pair (4,1): lines l1, l1+xX, l1-(1-x)X have offsets 0, -x, 1-x; x165b used 0, -x, -1-x). *)
(* x165_rayspec.m (2026-12-08, notes item 199): class -1 regions whose hard part has three lines on the X ray (kite masters at lambda = -1).
   Pair (A, B = A + X) collinear with fraction x; hard lines b + Q_i, Q_i = C_i + al_i x X.  Ray lines: C_i in {0, X, -X}, offsets
   v_i = g_i + al_i x.  At X^2 = 0, Feynman parameters collapse them:  Prod_i 1/(b + v_i X)^2 = Int dV f(V) 1/((b + V X)^2)^3,
   f = tent on [v_lo, v_hi] with its kink at v_mid (ordered offsets, the same order for all x in (0,1); for the kite {-1, 0, x} and {-1-x, -x, 0}).
   Shift b -> b - V X: the rest is a (tensor) bubble h(V) = Sum c E^s, E = -(C_t + (al_t x - V) X)^2 = A + B V (linear).
   f = 2 G(V, v_mid)/((v_mid - v_lo)(v_hi - v_mid)), G the Dirichlet Green function of d^2/dV^2 on [v_lo, v_hi], so
     Int dV f h = -2 [H2p(v_mid) - ((v_hi - v_mid) H2p(v_lo) + (v_mid - v_lo) H2p(v_hi))/(v_hi - v_lo)]/((v_mid - v_lo)(v_hi - v_mid)),
     H2p'' = h,  H2p = Sum c E^(s+2)/(B^2 (s+1)(s+2))  (B = 0: two plain antiderivatives).
   So the region is a sum of one-fold Euler terms (format of the class -1 bubble spec); for the kite (v_mid - v_lo)(v_hi - v_mid) = x.
   One numerator line (index -1) on the hard loop: N = -(b+R)^2 -> bubbles (2,h), (3,h), (3,h-1) and the vector bubble (P.R).
   No positive non-ray line: scaleless, the region vanishes.  Needs G0, Xv, cX, sq, Gb (x109b), specLin (x110q). *)
If[! ValueQ[rayChkL], rayChkL = {}];
rayLin[L_, n_] := Module[{e0 = L /. x -> 0, e1 = Coefficient[L, x], ph},   (* (L - i0)^(n - eps), L linear in x: {da, dal, db, dbe, R, facs, pre} or 0 *)
   ph[v_] := If[v > 0, v^(n - eps), (-v)^(n - eps) Exp[-I Pi (n - eps)]];
   Which[e0 == 0 && e1 == 0, 0,
    e0 == 0, {n, -1, 0, 0, 1, {}, ph[e1]},
    e0 + e1 == 0, {0, 0, n, -1, 1, {}, ph[e0]},
    e1 == 0, {0, 0, 0, 0, 1, {}, ph[e0]},
    0 < -e0/e1 < 1, None,
    True, {0, 0, 0, 0, (1 + e1 x/e0)^n, {{-e0/e1, -1}}, ph[e0]}]];
raySpec[idx_, iA_, iB_, hd_, tr_] := Module[{onRay, ray, nr, pos, num, aA = idx[[iA]], aB = idx[[iB]], off, ord, vlo, vmid, vhi, Dl, h, Ct, at,
    EV, A, B, hV, hE, tl, H2p, ev, total, ea0, eb0, R0 = 1, pre0, okb = True, terms = {}, why}, Catch[
   why[s_] := (AppendTo[whyNone, "class -1 ray: " <> s]; Throw[None, "ray"]);
   onRay[c_] := MemberQ[{{0, 0, 0}, cX, -cX}, c];
   ray = Select[hd, onRay[#[[1]]] &]; nr = Select[hd, ! onRay[#[[1]]] &];
   If[Length[ray] != 3 || ! AllTrue[ray[[All, 3]], # == 1 &], why["not three unit lines on the X ray"]];
   off = Table[Which[r[[1]] == {0, 0, 0}, 0, r[[1]] == cX, -1, True, 1] + r[[2]] x, {r, ray}];   (* x165c: cX.v = -X *)
   {vlo, vmid, vhi} = SortBy[off, (# /. x -> 1/2) &];
   If[! AllTrue[{vmid - vlo, vhi - vmid}, (# /. x -> 1/1000) > 0 && (# /. x -> 999/1000) > 0 &], why["ray offsets cross " <> ToString[InputForm[off]]]];
   Dl = Expand[vhi - vlo];
   pos = Select[nr, #[[3]] > 0 &]; num = Select[nr, #[[3]] < 0 &];
   If[pos === {}, Throw[<|"cls" -> "-1", "aexp" -> 2 - eps - aA - aB, "terms" -> {}|>, "ray"]];
   If[Length[pos] > 1 || Length[num] > 1 || (num =!= {} && num[[1, 3]] != -1), why["hard part beyond a (tensor) bubble"]];
   h = pos[[1, 3]]; {Ct, at} = pos[[1, {1, 2}]];
   EV = Expand[-sq[Ct, kV - at x]]; A = EV /. kV -> 0; B = Coefficient[EV, kV];    (* E = -P^2, P = C_t + (al_t x - V) X *)
   hV = If[num === {}, Gb[3, h, eps] pw[-1 - h - eps],
     With[{Cn = num[[1, 1]], an = num[[1, 2]]}, Gb[2, h, eps] pw[-h - eps] + (-sq[Cn, kV - an x] Gb[3, h, eps] +
         (Ct . G0 . Cn + (an x - kV) (Xv . Ct) + (at x - kV) (Xv . Cn)) (Gb[2, h, eps] + Gb[3, h, eps] - Gb[3, h - 1, eps])) pw[-1 - h - eps]]];
   If[B === 0,
    H2p = Integrate[Integrate[hV, kV], kV]; ev[v_] := (H2p /. kV -> v) /. pw[s_] :> pl[A, s],
    hE = Expand[Expand[hV /. kV -> (eE - A)/B] /. eE^k_. pw[s_] :> pw[s + k]];
    tl = If[Head[hE] === Plus, List @@ hE, {hE}];
    H2p = Total[(# /. pw[s_] :> pw[s + 2]/(B^2 (s + 1) (s + 2))) & /@ tl];
    ev[v_] := H2p /. pw[s_] :> pl[Expand[A + B v], s]];
   (* tent = 2 G(V, v_mid)/((v_mid - v_lo)(v_hi - v_mid)), G the Dirichlet Green function of d^2/dV^2 on [v_lo, v_hi] *)
   total = -2/((vmid - vlo) (vhi - vmid)) (ev[vmid] - ((vhi - vmid) ev[vlo] + (vmid - vlo) ev[vhi])/Dl);
   ea0 = 1 - aA; eb0 = 1 - aB; pre0 = (-1)^Total[idx] Gamma[aA + aB - 2 + eps]/(Gamma[aA] Gamma[aB]);
   Do[With[{e0 = -sq[t[[1]], 0], e1 = -sq[t[[1]], -t[[2]]] + sq[t[[1]], 0]}, With[{r = specLin[e0, e1, -t[[3]]]},
      If[e0 == 0 && e1 == 0, okb = False]; If[t[[3]] > 0 && e0 (e0 + e1) < 0, okb = False]; ea0 += r[[1]]; eb0 += r[[2]]; R0 *= r[[3]]; pre0 *= r[[4]]]], {t, tr}];
   If[! okb, why["tree vanishes inside (0,1)"]];
   tl = Expand[total]; tl = If[Head[tl] === Plus, List @@ tl, {tl}];
   Do[Module[{fs = If[Head[t] === Times, List @@ t, {t}], pf, cE, cXx, L, s, n, lin, ox, o1, Rt},
      pf = Cases[fs, _pl];
      If[Length[pf] != 1, why["term without a single power " <> ToString[InputForm[t]]]];
      If[AnyTrue[fs, Head[#] =!= pl && ! FreeQ[#, x] && ! FreeQ[#, eps] &], why["mixed factor in " <> ToString[InputForm[t]]]];
      cE = Times @@ Select[fs, Head[#] =!= pl && FreeQ[#, x] &]; cXx = Together[Times @@ Select[fs, Head[#] =!= pl && ! FreeQ[#, x] &]];
      {L, s} = List @@ pf[[1]]; n = Simplify[s + eps];
      If[! IntegerQ[n], why["power " <> ToString[InputForm[s]]]];
      lin = rayLin[Expand[L], n];
      If[lin === None, why["hard invariant vanishes inside (0,1)"]];
      If[lin =!= 0,
       ox = Exponent[Numerator[cXx], x, Min] - Exponent[Denominator[cXx], x, Min];
       o1 = Exponent[Expand[Numerator[cXx] /. x -> 1 - ktt], ktt, Min] - Exponent[Expand[Denominator[cXx] /. x -> 1 - ktt], ktt, Min];
       Rt = Together[R0 lin[[5]] cXx x^-ox (1 - x)^-o1];
       AppendTo[terms, {pre0 lin[[7]] cE, {ea0 + lin[[1]] + ox, -1 + lin[[2]], eb0 + lin[[3]] + o1, -1 + lin[[4]], Rt, lin[[6]]}}]]], {t, tl}];
   AppendTo[rayChkL, {pre0, ea0, eb0, R0, A, B, {vlo, vmid, vhi}, hV, terms}];   (* for x165_raytest *)
   <|"cls" -> "-1", "aexp" -> 2 - eps - aA - aB, "terms" -> terms|>, "ray"]];
