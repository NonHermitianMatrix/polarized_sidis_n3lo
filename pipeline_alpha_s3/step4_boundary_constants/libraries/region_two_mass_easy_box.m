(* region_two_mass_easy_box.m (2026-12-08, notes item 191(b)) = x137_box2me.m + invariants of fixed NEGATIVE sign on (0,1) (time-like) and arguments
   a E with a pole at an endpoint (F112: s = 0, M3 = -3x, a = 7/(3 x^2)).
   Feynman prescription: s, t, M3, M4 -> E - i delta (Im F = -delta (x_a + x_b)(x_c + x_d) < 0).  E < 0: E^-eps = e^(i pi eps) |E|^-eps;
   r_E = a E -> r_E - i delta D_E, D_E = Sum_j d r_E/d E_j (its sign must be fixed on (0,1) where it matters).
   r_E regular at both ends: H = F_eps(r_E) = 1 - Sum eps^n Li_n(r_E) (r_E > 1 with Im r_E > 0: complex-conjugate constants).
   r_E with a pole at an end: inversion F_eps(r) = Gamma(1+eps) Gamma(1-eps) (-r)^eps + Sum_n (-eps)^n Li_n(1/r) (r not in (0,1]);
   E^-eps (-r)^eps = (phases) |a|^eps, so the pure-power parts of all E-terms add to ONE term Gamma(1+eps) Gamma(1-eps) |a|^eps Sum_E sg ph.
   Keys: me2K[key] = <|"c0", "kap", "sg", "conj"|>, H = c0 + Sum_(k >= 1) eps^k kap sg^k Li_k(me2R[key]).
   "box2meExpr": the box (without 2 G(1+e) G(1-e)^2/(G(1-2e) e^2)/den) in closed form (x, eps, del = i0 size) for x139_why.wls.
   Load INSTEAD of x137_box2me.m. *)
me2Count = 0; me2R = <||>;
me2Val[p_, x0_] := Module[{q = Expand[p], m = 0}, If[q === 0, Infinity, While[PolynomialRemainder[q, (x - x0)^(m + 1), x] === 0, m++]; m]];
me2Roots[p_] := Module[{q = Expand[p]}, If[FreeQ[q, x], {}, Flatten[Table[{b2canL[#], f[[2]]} & /@ (x /. Solve[f[[1]] == 0, x]), {f, Select[FactorList[q], ! FreeQ[#[[1]], x] &]}], 1]]];
me2Let[r_] := Merge[Join[{<||>}, (<|#[[1]] -> #[[2]]|> &) /@ me2Roots[Numerator[Together[r]]], (<|#[[1]] -> -#[[2]]|> &) /@ me2Roots[Denominator[Together[r]]]], Total];
(* words of Li_k(r(x)) based at 0 *)
me2Li[r_, k_] := me2Li[r, k] = Module[{r0 = Together[r /. x -> 0]},
   If[k == 1, Merge[Join[{<|{} -> -Log[1 - r0]|>}, KeyValueMap[<|{#1} -> -#2|> &, me2Let[1 - r]]], Total],
    Merge[Join[{<|{} -> PolyLog[k, r0]|>}, Flatten[KeyValueMap[Function[{l, m}, KeyValueMap[<|Prepend[#1, l] -> m #2|> &, me2Li[r, k - 1]]], me2Let[r]]]], Total]]];
me2D[r_, k_, x0_] := With[{r0 = Together[r /. x -> x0], r1 = Together[D[r, x] /. x -> x0]},
   Which[r0 === 0, r1, k == 1, r1/(1 - r0), True, PolyLog[k - 1, r0] r1/r0]];
me2cj[kd_, v_] := If[kd["conj"], Conjugate[v], v];
me2W[key_, k_] := With[{kd = me2K[key]}, If[k == 0, If[kd["c0"] === 0, <||>, <|{} -> kd["c0"]|>],
    If[kd["kap"] === 0, <||>, Select[(kd["kap"] kd["sg"]^k me2cj[kd, #]) & /@ me2Li[me2R[key], k], # =!= 0 &]]]];
me2Jet[key_, w_, k_] := With[{kd = me2K[key], r = me2R[key]}, Switch[w,
    "T0", If[k == 0, kd["c0"], If[kd["kap"] === 0, 0, kd["kap"] kd["sg"]^k me2cj[kd, PolyLog[k, Together[r /. x -> 0]]]]],
    "T1", If[k == 0 || kd["kap"] === 0, 0, kd["kap"] kd["sg"]^k me2cj[kd, me2D[r, k, 0]]],
    "A0", If[k == 0, kd["c0"], If[kd["kap"] === 0, 0, kd["kap"] kd["sg"]^k me2cj[kd, PolyLog[k, Together[r /. x -> 1]]]]],
    "A1", If[k == 0 || kd["kap"] === 0, 0, kd["kap"] kd["sg"]^k me2cj[kd, me2D[r, k, 1]]], _, 0]];
(* |a| = cst x^al (1-x)^be Prod (1 - x/rho)^m *)
me2Pow[a_] := Module[{t = Together[a], rts, lc, al = 0, be = 0, cst, facs = {}},
   rts = Join[me2Roots[Numerator[t]], {#[[1]], -#[[2]]} & /@ me2Roots[Denominator[t]]];
   lc = Simplify[t/Product[(x - q[[1]])^q[[2]], {q, rts}]];
   If[! FreeQ[lc, x], Return[None, Module]];
   cst = Abs[lc];
   Do[Which[q[[1]] == 0, al += q[[2]], q[[1]] == 1, be += q[[2]], True, cst *= Abs[q[[1]]]^q[[2]]; AppendTo[facs, {q[[1]], q[[2]]}]], {q, rts}];
   {cst, al, be, facs}];
me2Bad[r_] := AnyTrue[Join[Keys[me2Let[r]], Keys[me2Let[1 - r]]], NumericQ[#] && Im[#] == 0 && 0 <= # <= 1 && ! (# == 0 && (r /. x -> 0) == 0) &];
me2In[p_] := AnyTrue[me2Roots[p], With[{l = #[[1]]}, NumericQ[l] && Im[l] == 0 && 0 < l < 1] &];
If[! ValueQ[me2Saved], DownValues[t3Hw0] = DownValues[t3Hw] /. t3Hw -> t3Hw0; DownValues[jet0] = DownValues[jet] /. jet -> jet0; me2Saved = True;
  Clear[t3Hw, jet];
  t3Hw[key_, k_] := If[StringQ[key] && StringStartsQ[key, "me2_"], me2W[key, k], t3Hw0[key, k]];
  jet[key_, w_, k_] := If[StringQ[key] && StringStartsQ[key, "me2_"], me2Jet[key, w, k], jet0[key, w, k]]];
me2Spec[idx_, iA_, iB_, hd_, tr_] := Module[{aA = idx[[iA]], aB = idx[[iB]], E4, zp, a1, b1, c1, d1, inv, sg = {1, 1, -1, -1}, mir = False, ok = True,
    ea, eb, R = 1, pre, den, av, terms = {}, why, bad = None, sgn, aS, sv, rho0, k0, k1, rho, ppc = 0, bx = 0},
   why[s_] := (AppendTo[whyNone, "class -1 2me box: " <> s]; Return[Null, Module]);
   If[! AllTrue[hd[[All, 3]], # == 1 &], why["dotted or numerator hard line"]];
   E4[i_, j_] := Expand[-sq[hd[[i, 1]] - hd[[j, 1]], -(hd[[i, 2]] - hd[[j, 2]]) x]];
   zp = Select[Subsets[Range[4], {2}], E4 @@ # === 0 &];
   With[{dj = SelectFirst[Subsets[zp, {2}], Intersection @@ # === {} &, None]}, If[dj === None, why["light-like legs not opposite: " <> ToString[zp]]];
     {a1, b1} = dj[[1]]; {c1, d1} = dj[[2]]];
   inv = {E4[a1, c1], E4[b1, d1], E4[b1, c1], E4[a1, d1]};   (* s, t, M3, M4; one may vanish identically (its term drops) *)
   If[Count[inv, 0] > 1, why["more than one vanishing invariant"]];
   If[AnyTrue[inv, Exponent[#, x] > 1 &], why["invariant not linear in x"]];
   If[AnyTrue[DeleteCases[inv, 0], ((# /. x -> 1) == 0) &], mir = True];
   If[mir && AnyTrue[DeleteCases[inv, 0], ((# /. x -> 0) == 0) &], why["invariants vanish at both ends"]];
   If[mir, inv = Expand[inv /. x -> 1 - x]];
   sgn = Table[If[inv[[q]] === 0, 0, With[{e0 = inv[[q]] /. x -> 0, e1 = inv[[q]] /. x -> 1}, Which[e0 >= 0 && e1 > 0, 1, e0 <= 0 && e1 < 0, -1, True, None]]], {q, 4}];
   If[MemberQ[sgn, None], why["invariant changes sign in (0,1) " <> ToString[InputForm[inv]]]];
   den = Expand[inv[[1]] inv[[2]] - inv[[3]] inv[[4]]];
   If[den === 0, why["s t = M3 M4"]];
   If[me2In[den], why["Landau zero inside (0,1)"]];
   aS = (m3S + m4S - sS - tS)/(m3S m4S - sS tS); sv = Thread[{sS, tS, m3S, m4S} -> inv];
   av = Together[aS /. sv];
   ea = 1 - aA; eb = 1 - aB; If[mir, {ea, eb} = {eb, ea}];
   pre = (-1)^Total[idx] Gamma[aA + aB - 2 + eps]/(Gamma[aA] Gamma[aB]) 2 Gamma[1 + eps] Gamma[1 - eps]^2/(Gamma[1 - 2 eps] eps^2);
   Do[With[{e0m = -sq[t[[1]], 0], e1m = -sq[t[[1]], -t[[2]]] + sq[t[[1]], 0]}, With[{e0 = If[mir, e0m + e1m, e0m], e1 = If[mir, -e1m, e1m]},
      With[{r = specLin[e0, e1, -t[[3]]]}, If[(e0 == 0 && e1 == 0) || (t[[3]] > 0 && e0 (e0 + e1) < 0), ok = False];
       ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]]]]], {t, tr}];
   If[! ok, why["tree vanishes inside (0,1)"]];
   rho0 = Together[R/den];
   k0 = me2Val[Numerator[rho0], 0] - me2Val[Denominator[rho0], 0]; k1 = me2Val[Numerator[rho0], 1] - me2Val[Denominator[rho0], 1];
   rho = Together[rho0/(x^k0 (1 - x)^k1)];
   Do[If[inv[[q]] =!= 0, Module[{E = inv[[q]], e0, e1, r, w, al = -1, be = -1, facs = {}, cst, key, phE, Dq, sr, rh},
       e0 = E /. x -> 0; e1 = Coefficient[E, x];
       phE = If[sgn[[q]] == -1, Exp[I Pi eps], 1];
       If[e0 == 0, al = -2; cst = Abs[e1]^-eps, cst = Abs[e0]^-eps; If[e1 != 0, facs = {{-e0/e1, -1}}]];
       r = Together[av E];
       Dq = Together[Total[D[aS {sS, tS, m3S, m4S}[[q]], #] & /@ {sS, tS, m3S, m4S}] /. sv];
       sr = Which[Dq === 0, 0, me2In[Numerator[Dq]] || me2In[Denominator[Dq]], None, True, -Sign[Dq /. x -> 1/2]];   (* Im r_E = sr 0 *)
       rh = r /. x -> 1/2;
       If[(Denominator[r] /. x -> 0) != 0 && (Denominator[r] /. x -> 1) != 0,
        If[me2Bad[r], bad = "letter of Li_n(a E) in [0,1]: " <> ToString[InputForm[r]]; Break[]];
        If[rh > 1 && ! MemberQ[{1, -1}, sr], bad = "i0 of a E undetermined on the cut"; Break[]];
        key = "me2_" <> ToString[++me2Count]; me2R[key] = r; me2K[key] = <|"c0" -> 1, "kap" -> -1, "sg" -> 1, "conj" -> (sr === 1)|>;
        bx += sg[[q]] phE Abs[E]^-eps Hypergeometric2F1[1, -eps, 1 - eps, r + I sr del],
        w = Together[1/r];
        If[(Denominator[w] /. x -> 0) == 0 || (Denominator[w] /. x -> 1) == 0, bad = "a E singular at an endpoint, 1/(a E) too"; Break[]];
        If[me2Bad[w], bad = "letter of Li_n(1/(a E)) in [0,1]: " <> ToString[InputForm[w]]; Break[]];
        If[(rh > 0 || (w /. x -> 1/2) > 1) && ! MemberQ[{1, -1}, sr], bad = "i0 of a E undetermined (inversion)"; Break[]];
        ppc += sg[[q]] phE If[rh > 0, Exp[-I sr Pi eps], 1];
        key = "me2_" <> ToString[++me2Count]; me2R[key] = w; me2K[key] = <|"c0" -> 0, "kap" -> 1, "sg" -> -1, "conj" -> (sr === -1)|>;   (* Im w = -sr 0 *)
        bx += sg[[q]] phE Abs[E]^-eps (1 - Hypergeometric2F1[1, eps, 1 + eps, w - I sr del])];
       AppendTo[terms, {pre sg[[q]] phE cst, {"t3", ea + k0, al, eb + k1, be, rho, facs, key}}]]], {q, 4}];
   If[bad =!= None, why[bad]];
   With[{pp = Simplify[ppc]}, If[pp =!= 0, Module[{pw = me2Pow[av], key},
       If[pw === None, why["|a| not a product of linear factors"]];
       key = "me2_" <> ToString[++me2Count]; me2R[key] = 0; me2K[key] = <|"c0" -> 1, "kap" -> 0, "sg" -> 1, "conj" -> False|>;
       bx += pp Gamma[1 + eps] Gamma[1 - eps] Abs[av]^eps;
       AppendTo[terms, {pre Gamma[1 + eps] Gamma[1 - eps] pp pw[[1]]^eps, {"t3", ea + k0, -1 + pw[[2]], eb + k1, -1 + pw[[3]], rho, pw[[4]], key}}]]]];
   <|"cls" -> "-1", "aexp" -> 2 - eps - aA - aB, "terms" -> terms, "box2me" -> {mir, inv}, "box2meExpr" -> bx, "box2meDen" -> den|>];
