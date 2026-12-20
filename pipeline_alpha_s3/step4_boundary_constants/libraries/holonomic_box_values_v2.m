(* holonomic_box_values_v2.m (2026-12-13, notes item 226; = holonomic_box_values.m with a non-recursive library check of U(0): in x186b the check called the library, whose words call b2U0, which called the check: $RecursionLimit, the top-level loop was aborted) = x186_holo.m with hoPsiMax = x179c_holo.m with (i) the closed form of the box value U(0) (one-mass box, all orders) in place of the library recursion and its disk cache, (ii) holoC: the same integrals as short combinations of transport coefficients HJ (no word expansion).  x179c_holo.m (= x179b_holo.m with Psi(0) through eps^(K+1) instead of K+2 and a disk cache of the box constant U(0), key = box line and order: its cost grows ~75x per order, measured 0.4 s, 30 s at orders 3, 4).  x179b_holo.m (= x179_holo.m without MatrixPower; x179_holo.m = x178b_holo.m with linear-time accumulation in hoJ and Expand in place of Together on the word coefficients; 2026-12-12, notes item 222): the hard-loop integrals of class -1 as matrix elements of ONE transport matrix.
   Object:  T = Int_0^1 dt t^(a + al eps) (1-t)^(b + be eps) rho(t) Prod_f (1 - t/s_f)^(g_f eps) H(t),   H = u or v (region_three_mass_triangle.m).
   H is the first component of a chain Psi with dPsi = eps N(t) Psi dt, N = Sum_s N_s/(t - s), constant matrices N_s:
     u: Psi = (u, f3, 1),  N = {{A44, A43, A41}, {0, L3, 0}, {0, 0, 0}};   v: Psi = (v, 1),  N = {{A44 - A22, A42}, {0, 0}};
   Psi is holomorphic at t = 0 (N_0 Psi(0) = 0).  With the twist w = t^(al eps)(1-t)^(be eps) Prod(...)^(g eps), Y = w Psi obeys
     dY = eps M Y dt,  M_s = N_s + (twist exponent at s) 1.
   (1) Reduction (exact forms): Int_0^1 d(q Y) = 0 for a rational row vector q (the exponents of Y at 0 and 1 are non-zero multiples of
       eps: boundary terms vanish by analytic continuation), i.e. Int (q' + eps q M) Y = 0.  With q = u (t-p)^-n and q = u t^(n+1) every
       rational r(t) e_1 = t^a (1-t)^b rho e_1 is lowered to simple poles:  T = Sum_s c_s(eps) . J_s,  J_s = Int_0^1 Y dt/(t - s).
   (2) J_s is a row of the regularized transport of the extended connection (Y, E), E' = eps Y/(t - s), from the tangential base point
       at 0 to the one at 1.  With V_k[w] = Nt_w Psi(0) (Nt_0 = N_0, Nt_s = M_s; words w of length k, no shuffles):
         J_s = Sum_(j,k,w) (-al)^j eps^(j+k) G(0^j, s, w; 1) V_k[w]
               + [s = 0]  Psi(0)/(al eps)                               (E(0) = Psi(0)/al)
               + [s = 1]  (-1/eps) M_1^-1 Sum_(k,w) eps^k G(w;1) V_k[w]   (constant part of (1-t)^(eps M_1ext): left null vector (-M_1^-1, 1))
       G(w;1) shuffle-regularized (leading 1, trailing 0) = G1[w] of eps_expansion_one_fold.m (regG downstream).
   Output format of t3Series: orders -2..K (position k + 3), Association word -> coefficient.
   Load after region_two_mass_hard_box.m (apartC, b2canL, b2D, b2U0, b2V0), bubble_words_fix.m (b2pf) and region_three_mass_triangle.m (t3F, t3L3, t3H0). *)
(* canonical letter: integers and rationals as they are, any other number through RootReduce (Element[.., Rationals] does not decide for
   nested radicals: t3can of x124 leaves an unevaluated If for Sqrt[7/3] (6 - Sqrt[21])/5 = (7 - 2 Sqrt[21])/5 with a sign) *)
hoC[l_] := If[NumericQ[l] && ! (IntegerQ[l] || Head[l] === Rational), Expand[ToRadicals[RootReduce[l]]], l];
hoTab[f_Association] := KeyMap[hoC, f];
hoN["u"] := {{hoTab[t3F["44"]], hoTab[t3F["43"]], hoTab[t3F["41"]]}, {<||>, hoTab[KeyMap[First, t3L3]], <||>}, {<||>, <||>, <||>}};
hoN["v"] := {{hoTab[t3F["v"]], hoTab[t3F["42"]]}, {<||>, <||>}};
hoPsi0["u", k_] := {t3H0["u", k], Log[2]^k/k!, Boole[k == 0]};
hoPsi0["v", k_] := {t3H0["v", k], Boole[k == 0]};
(* box chains (region_two_mass_hard_box.m, notes item 188):  U' = eps [bb U + aT u + Sum_j a_j g_j],  V' = eps [bbV V + aT v + aF],  g_j = f3, a constant c^-eps,
   or a linear bubble E(x)^-eps (letters b2linL[E]);  U(0) = b2U0, V(0) = b2V0 (residue conditions of x126). *)
hoBoxQ[key_] := StringQ[key] && (StringStartsQ[key, "b2U_"] || StringStartsQ[key, "b2V_"]);
hoOth[d_] := DeleteDuplicates[Select[d["src"][[All, 2]], # =!= "f3" &]];
hoN[key_String] /; hoBoxQ[key] := hoN[key] = Module[{q = b2Split[key], d, src, oth, n, mat, e = <||>},
   d = b2D[q[[1]]];
   If[q[[2]] === "V", Return[{{hoTab[d["bbV"]], hoTab[d["aT"]], hoTab[d["aF"]]}, {e, hoTab[t3F["v"]], hoTab[t3F["42"]]}, {e, e, e}}, Module]];
   src = d["src"]; oth = hoOth[d]; n = 4 + Length[oth];
   mat = Table[e, {n}, {n}];
   mat[[1, 1]] = hoTab[d["bb"]]; mat[[1, 2]] = hoTab[d["aT"]];
   mat[[1, 3]] = hoTab[Merge[Select[src, #[[2]] === "f3" &][[All, 1]], Total]];
   Do[mat[[1, 4 + j]] = hoTab[Merge[Select[src, #[[2]] === oth[[j]] &][[All, 1]], Total]], {j, Length[oth]}];
   mat[[2, 2]] = hoTab[t3F["44"]]; mat[[2, 3]] = hoTab[t3F["43"]]; mat[[2, 4]] = hoTab[t3F["41"]];
   mat[[3, 3]] = hoTab[KeyMap[First, t3L3]];
   Do[If[oth[[j, 1]] === "lin", mat[[4 + j, 4 + j]] = hoTab[KeyMap[First, b2linL[oth[[j, 2]]]]]], {j, Length[oth]}];
   mat];
hoPsi0[key_String, k_] /; hoBoxQ[key] := Module[{q = b2Split[key], d}, d = b2D[q[[1]]];
   If[q[[2]] === "V", {b2V0[q[[1]], k], t3V0[k], Boole[k == 0]},
    Join[{b2U0[q[[1]], k], t3H0["u", k], Log[2]^k/k!, Boole[k == 0]}, Table[b2pf[b2cL[If[o[[1]] === "c", o[[2]], o[[2]] /. x -> 0]], k], {o, hoOth[d]}]]]];
hoTr[p_, n_] := If[p === 0, 0, With[{e = Expand[p]}, Sum[eps^j Coefficient[e, eps, j], {j, 0, n}]]];
(* reduction coefficients: polynomials in eps over algebraic numbers, each coefficient in canonical radical form *)
hoTrA[p_, n_] := If[p === 0, 0, With[{e = Expand[p]}, Sum[eps^j hoC[Coefficient[e, eps, j]], {j, 0, n}]]];
(* V_k and J_s for one function and one twist *)
hoData[key_, al_, be_, facs_, K_] := hoData[key, al, be, facs, K] = Module[{nt = hoN[key], dim, id, tw, lets, mat, Mm, Nt, V, psi0, m1i},
   dim = Length[nt]; id = IdentityMatrix[dim];
   tw = Merge[{<|0 -> al, 1 -> be|>, Association[(hoC[#[[1]]] -> #[[2]]) & /@ facs]}, Total];
   lets = Union[Flatten[Keys /@ Flatten[nt]], Keys[tw]];
   mat[s_] := Map[Lookup[#, Key[s], 0] &, nt, {2}];
   Mm = Association[Table[s -> mat[s] + Lookup[tw, Key[s], 0] id, {s, lets}]];
   Nt = Association[Table[s -> If[s === 0, mat[0], Mm[s]], {s, lets}]];
   If[al === 0 || MemberQ[Eigenvalues[Mm[0]], 0] || MemberQ[Eigenvalues[Mm[1]], 0], Throw["holo: zero exponent at an endpoint"]];
   psi0 = Sum[eps^j hoPsi0[key, j], {j, 0, K + 1}];   (* x179c: order K + 1 is the highest that enters (V[0] and the 1/eps terms at s = 0, 1) *)
   If[AnyTrue[Flatten[CoefficientList[#, eps] & /@ Expand[mat[0] . psi0]], ! PossibleZeroQ[#] &], Throw["holo: Psi(0) not in the kernel of the residue at 0"]];
   V[0] = <|{} -> Map[hoTr[#, K + 1] &, psi0]|>;
   V[k_] := V[k] = Select[Merge[Flatten[Table[If[AllTrue[Flatten[Nt[s]], # === 0 &], {},
          KeyValueMap[Prepend[#1, s] -> Map[Function[e, hoTr[e, K + 1 - k]], Nt[s] . #2] &, V[k - 1]]], {s, lets}]], Total], AnyTrue[#, Function[e, e =!= 0]] &];
   m1i = Inverse[Mm[1]];
   <|"dim" -> dim, "lets" -> lets, "M" -> Mm, "V" :> Table[V[k], {k, 0, K + 1}], "psi0" -> psi0, "m1i" -> m1i, "al" -> al|>];
(* J_s: Association {order n, word} -> vector, n = -1..K *)
hoJ[key_, al_, be_, facs_, K_, s_] := hoJ[key, al, be, facs, K, s] = Module[{d = hoData[key, al, be, facs, K], add},
   add[n_, w_, vec_] := If[n <= K && AnyTrue[vec, # =!= 0 &] && ! (w =!= {} && AllTrue[w, # === 0 &]), Sow[{n, w} -> vec]];
   Merge[Flatten[Last[Reap[Do[KeyValueMap[Function[{w, vec}, Do[With[{cv = Map[Coefficient[#, eps, dd] &, vec]}, If[AnyTrue[cv, # =!= 0 &],
          Do[add[j + k + dd, Join[ConstantArray[0, j], If[s === 0, {0}, {s}], w], (-al)^j cv], {j, 0, K - k - dd}];
          If[s === 1, add[k + dd - 1, w, -(d["m1i"] . cv)]]]], {dd, 0, K + 1 - k}]], d["V"][[k + 1]]], {k, 0, K + 1}];
   If[s === 0, Do[add[dd - 1, {}, Map[Coefficient[#, eps, dd] &, d["psi0"]]/al], {dd, 0, K + 1}]]]]], Total]];
holoSeries[a_Integer, al_, b_Integer, be_, rho_, facs_List, key_String, K_Integer] := Module[{d = hoData[key, al, be, facs, K], dim, zero, Kc = K + 2,
    lets, Mp, MS, inv, pole = <||>, poly = <||>, pts, get, cs, res},
   dim = d["dim"]; zero = ConstantArray[0, dim]; lets = d["lets"];
   Mp[p_] := Lookup[d["M"], Key[p], ConstantArray[0, {dim, dim}]];
   MS = Total[Values[d["M"]]];
   (* (c0 - eps mm)^-1, truncated.  Powers by repeated products: MatrixPower[mm, 0] is refused for a singular mm (residue at a pole of rho that
      is a letter without twist, e.g. the roots of 7 + 14 x - 5 x^2) *)
   inv[c0_, mm_] := (1/c0) Total[MapIndexed[(eps/c0)^(#2[[1]] - 1) #1 &, NestList[# . mm &, IdentityMatrix[dim], Kc]]];
   get[as_, k_] := Lookup[as, Key[k], zero];
   Do[If[pc[[1]] === "poly", poly[pc[[3]]] = get[poly, pc[[3]]] + pc[[2]] UnitVector[dim, 1],
     With[{k = {hoC[pc[[3]]], pc[[4]]}}, pole[k] = get[pole, k] + pc[[2]] UnitVector[dim, 1]]], {pc, apartC[Together[x^a (1 - x)^b rho]]}];
   (* higher poles -> simple poles *)
   pts = Union[Keys[pole][[All, 1]]];
   Do[Do[With[{v = get[pole, {p, m}]}, If[AnyTrue[v, # =!= 0 &], Module[{u = -Map[hoTrA[#, Kc] &, v . inv[m - 1, Mp[p]]], n = m - 1},
          pole = KeyDrop[pole, {{p, m}}];
          Do[If[s =!= p, With[{w = Map[hoTrA[#, Kc] &, eps (u . Mp[s])], del = s - p}, If[AnyTrue[w, # =!= 0 &],
               Do[pole[{p, j}] = Map[hoTrA[#, Kc] &, get[pole, {p, j}] + w/del^(n - j + 1)], {j, 1, n}];
               pole[{s, 1}] = Map[hoTrA[#, Kc] &, get[pole, {s, 1}] - w/del^n]]]], {s, lets}]]]],
      {m, Max[Append[Select[Keys[pole], #[[1]] === p &][[All, 2]], 1]], 2, -1}], {p, pts}];
   (* polynomial part -> simple poles *)
   Do[With[{v = get[poly, n]}, If[AnyTrue[v, # =!= 0 &], Module[{u = Map[hoTrA[#, Kc] &, v . inv[n + 1, -MS]]},
        poly = KeyDrop[poly, {n}];
        Do[With[{w = Map[hoTrA[#, Kc] &, eps (u . Mp[s])]}, If[AnyTrue[w, # =!= 0 &],
            Do[If[! (s === 0), poly[i] = Map[hoTrA[#, Kc] &, get[poly, i] - s^(n - i) w]], {i, 0, n - 1}];
            If[! (s === 0), pole[{s, 1}] = Map[hoTrA[#, Kc] &, get[pole, {s, 1}] - s^(n + 1) w]]]], {s, lets}]]]],
    {n, Max[Append[Keys[poly], -1]], 0, -1}];
   pole = Select[pole, AnyTrue[#, Function[e, Expand[e] =!= 0]] &];
   If[AnyTrue[Keys[pole], #[[2]] != 1 &] || AnyTrue[Values[poly], AnyTrue[#, Function[e, Expand[e] =!= 0]] &], Throw["holo: reduction incomplete"]];
   cs = Association[KeyValueMap[#1[[1]] -> Map[Function[e, hoTrA[e, Kc]], #2] &, pole]];
   (* T = Sum_s c_s . J_s *)
   res = Merge[Flatten[KeyValueMap[Function[{s, c}, KeyValueMap[Function[{nw, vec}, Table[With[{cm = Map[Coefficient[#, eps, m] &, c]},
            If[AllTrue[cm, # === 0 &] || nw[[1]] + m > K, Nothing, {nw[[1]] + m, hoC /@ nw[[2]]} -> cm . vec]], {m, 0, Kc}]],
        hoJ[key, al, be, facs, K, s]]], cs]], Total];
   Table[Select[Map[Expand, Association[KeyValueMap[If[#1[[1]] == k, #1[[2]] -> #2, Nothing] &, res]]], # =!= 0 &], {k, -2, K}]];

(* (i) U(0) in closed form.  At t = 0 one mass of the box lines with s(1) = 0 vanishes: the hard region is the one-mass box, known to all orders,
     eps^2 s tau Box/cG = 2 [ s^-eps F(S/tau) + tau^-eps F(S/s) - M^-eps F(M S/(s tau)) ],  F(z) = 2F1(1, -eps; 1 - eps; z) = 1 - Sum_k eps^k Li_k(z),
   S = s + tau - M, Euclidean E = -P^2 (E < 0: E^-eps = (-E)^-eps e^(i Pi eps), i.e. E - i0; then z > 1 means z - i0 = the branch of PolyLog).
   Checked against the library recursion (orders 0..3) for every line at first use. *)
hoPf[a_, n_] := If[n == 0, 1, a^n/n!];
hoLg[e_] := If[e > 0, Log[e], Log[-e] - I Pi];
hoBoxT[e_, z_, k_] := hoPf[-hoLg[e], k] - Sum[PolyLog[j, z] hoPf[-hoLg[e], k - j], {j, 1, k}];
hoU0c[id_, k_] := Module[{ln = b2D[id]["line"] /. x -> 0, s, tau, M, S},
   s = ln[[1]]; tau = ln[[2]]; M = If[ln[[3]] === 0, ln[[4]], ln[[3]]]; S = s + tau - M;
   2 (hoBoxT[s, S/tau, k] + hoBoxT[tau, S/s, k] - hoBoxT[M, M S/(s tau), k])];
hoU0Q[id_] := With[{ln = b2D[id]["line"] /. x -> 0}, b2D[id]["sZero"] =!= 0 && Count[ln[[{3, 4}]], 0] == 1 && FreeQ[ln[[{1, 2}]], 0]];
hoFixW[e_] := e /. G1[w_] :> G1[(hoC[# /. HoldPattern[If[_NotElement, bb_, _]] :> bb]) & /@ w];
hoU0raw = False;      (* True inside the check: b2U0 is then the library recursion throughout (its words of U call b2U0 at lower orders) *)
hoU0chk[id_] := (hoU0chk[id] = True;
   Module[{dif = Block[{hoU0raw = True}, Table[Abs[N[gValue[hoFixW[b2U0Raw[id, k]]] - hoU0c[id, k], 20]], {k, 0, 2}]]},
    Print["x186: U(0) closed form vs library, line ", InputForm[b2D[id]["line"] /. x -> 0], ": differences ", InputForm[N[dif, 3]]];
    If[! TrueQ[Max[dif] < 10^-12], Print["x186: U(0) closed form disagrees with the library"]; Exit[7]]]; True);
If[! ValueQ[hoU0Wrapped], hoU0Wrapped = True;
  DownValues[b2U0Raw] = DownValues[b2U0] /. b2U0 -> b2U0Raw; Clear[b2U0];
  b2U0[id_, k_] := If[hoU0Q[id] && ! hoU0raw, hoU0chk[id]; hoU0c[id, k], b2U0Raw[id, k]]];
(* (ii) compact form.  J_s = Sum_n eps^n HJ[s, n] + [s = 0] Psi(0)/(al eps) for s != 1, and J_1 is eliminated by the exact form d(Y):
     0 = Int_0^1 d(u Y) = eps Sum_s u M_s J_s  ->  J_1 = -M_1^-1 Sum_(s != 1) M_s J_s.
   HJ[s, n] (vector) = eps^n coefficient of Int_0^1 dt t^(al eps) F(t)/(t - s)  (s = 0: F -> F - Psi(0)),  F' = eps Sum Nt_sigma F/(t - sigma),
   F(0) = Psi(0): a convergent integral, = the word sum of (2) without the endpoint terms.  Key of the object: {"HJ", hid, s, component, n};
   hid = name of (chain, twist); definition data in hoDefs[hid] (written by the caller to keyval/hj/<hid>.def.m). *)
hoDefs = <||>; If[! ValueQ[hoPsiMax], hoPsiMax = 6];    (* Psi(0) orders kept in the definition: HJ[., n] needs them through n *)
hoId[key_, al_, be_, facs_] := hoId[key, al, be, facs] = Module[{tag = If[hoBoxQ[key], {b2Split[key][[2]], b2D[b2Split[key][[1]]]["line"]}, key], hid, d, nt, mat, tw, lets, id},
   hid = "h" <> IntegerString[Hash[ToString[{tag, al, be, Sort[facs]}, InputForm], "MD5"], 36];
   nt = hoN[key]; id = IdentityMatrix[Length[nt]];
   tw = Merge[{<|0 -> al, 1 -> be|>, Association[(hoC[#[[1]]] -> #[[2]]) & /@ facs]}, Total];
   lets = Union[Flatten[Keys /@ Flatten[nt]], Keys[tw]];
   mat[s_] := Map[Lookup[#, Key[s], 0] &, nt, {2}];
   hoDefs[hid] = <|"tag" -> tag, "al" -> al, "be" -> be, "facs" -> facs, "lets" -> lets,
     "Nt" -> Association[Table[s -> If[s === 0, mat[0], mat[s] + Lookup[tw, Key[s], 0] id], {s, lets}]],
     "psi0" -> Sum[eps^j hoPsi0[key, j], {j, 0, hoPsiMax}]|>;
   hid];
holoC[a_Integer, al_, b_Integer, be_, rho_, facs_List, key_String, K_Integer] := Module[{d = hoData[key, al, be, facs, K], dim, zero, Kc = K + 2,
    lets, Mp, MS, inv, pole = <||>, poly = <||>, pts, get, cs, res, hid},
   dim = d["dim"]; zero = ConstantArray[0, dim]; lets = d["lets"];
   Mp[p_] := Lookup[d["M"], Key[p], ConstantArray[0, {dim, dim}]];
   MS = Total[Values[d["M"]]];
   (* (c0 - eps mm)^-1, truncated.  Powers by repeated products: MatrixPower[mm, 0] is refused for a singular mm (residue at a pole of rho that
      is a letter without twist, e.g. the roots of 7 + 14 x - 5 x^2) *)
   inv[c0_, mm_] := (1/c0) Total[MapIndexed[(eps/c0)^(#2[[1]] - 1) #1 &, NestList[# . mm &, IdentityMatrix[dim], Kc]]];
   get[as_, k_] := Lookup[as, Key[k], zero];
   Do[If[pc[[1]] === "poly", poly[pc[[3]]] = get[poly, pc[[3]]] + pc[[2]] UnitVector[dim, 1],
     With[{k = {hoC[pc[[3]]], pc[[4]]}}, pole[k] = get[pole, k] + pc[[2]] UnitVector[dim, 1]]], {pc, apartC[Together[x^a (1 - x)^b rho]]}];
   (* higher poles -> simple poles *)
   pts = Union[Keys[pole][[All, 1]]];
   Do[Do[With[{v = get[pole, {p, m}]}, If[AnyTrue[v, # =!= 0 &], Module[{u = -Map[hoTrA[#, Kc] &, v . inv[m - 1, Mp[p]]], n = m - 1},
          pole = KeyDrop[pole, {{p, m}}];
          Do[If[s =!= p, With[{w = Map[hoTrA[#, Kc] &, eps (u . Mp[s])], del = s - p}, If[AnyTrue[w, # =!= 0 &],
               Do[pole[{p, j}] = Map[hoTrA[#, Kc] &, get[pole, {p, j}] + w/del^(n - j + 1)], {j, 1, n}];
               pole[{s, 1}] = Map[hoTrA[#, Kc] &, get[pole, {s, 1}] - w/del^n]]]], {s, lets}]]]],
      {m, Max[Append[Select[Keys[pole], #[[1]] === p &][[All, 2]], 1]], 2, -1}], {p, pts}];
   (* polynomial part -> simple poles *)
   Do[With[{v = get[poly, n]}, If[AnyTrue[v, # =!= 0 &], Module[{u = Map[hoTrA[#, Kc] &, v . inv[n + 1, -MS]]},
        poly = KeyDrop[poly, {n}];
        Do[With[{w = Map[hoTrA[#, Kc] &, eps (u . Mp[s])]}, If[AnyTrue[w, # =!= 0 &],
            Do[If[! (s === 0), poly[i] = Map[hoTrA[#, Kc] &, get[poly, i] - s^(n - i) w]], {i, 0, n - 1}];
            If[! (s === 0), pole[{s, 1}] = Map[hoTrA[#, Kc] &, get[pole, {s, 1}] - s^(n + 1) w]]]], {s, lets}]]]],
    {n, Max[Append[Keys[poly], -1]], 0, -1}];
   pole = Select[pole, AnyTrue[#, Function[e, Expand[e] =!= 0]] &];
   If[AnyTrue[Keys[pole], #[[2]] != 1 &] || AnyTrue[Values[poly], AnyTrue[#, Function[e, Expand[e] =!= 0]] &], Throw["holo: reduction incomplete"]];
   cs = Association[KeyValueMap[#1[[1]] -> Map[Function[e, hoTrA[e, Kc]], #2] &, pole]];
   (* eliminate J_1 *)
   If[KeyExistsQ[cs, 1], With[{c1 = cs[1] . d["m1i"]},
     Do[If[s =!= 1, cs[s] = Map[hoTrA[#, Kc] &, get[cs, s] - c1 . Mp[s]]], {s, lets}]; cs = KeyDrop[cs, {1}]]];
   hid = hoId[key, al, be, facs];
   res = Merge[Flatten[KeyValueMap[Function[{s, c}, Table[With[{cm = Map[Coefficient[#, eps, m] &, c]},
         {Table[If[cm[[q]] === 0, Nothing, {m + n, {"HJ", hid, s, q, n}} -> cm[[q]]], {q, dim}, {n, 0, K - m}],
          If[s === 0, Table[With[{v = cm . Map[Coefficient[#, eps, dd] &, d["psi0"]]/al}, If[v === 0 || m + dd - 1 > K, Nothing, {m + dd - 1, {}} -> v]], {dd, 0, K + 1}], {}]}], {m, 0, Kc}]], cs]], Total];
   Table[Select[Map[Expand, Association[KeyValueMap[If[#1[[1]] == k, #1[[2]] -> #2, Nothing] &, res]]], # =!= 0 &], {k, -2, K}]];
