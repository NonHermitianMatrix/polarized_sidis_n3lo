(* x147_ombox.m (2026-12-08, notes item 192): massless ONE-mass box at one point, all orders in eps.  Hard part of the soft x hard region
   of F88 m45, F89 m70/m72, F91 m51, F92 m34 (the leg K of the k1 box has K^2 = y -> 0 at leading power).
   Lines in cyclic order l1..l4, light-like legs between (l1,l2), (l2,l3), (l3,l4); s = E(l1,l3), t = E(l2,l4), M = E(l1,l4), E = -P^2 - i0;
   normalization of x146 (Box_E = Gamma(2+eps) Int_simplex (s x1 x3 + t x2 x4 + M x1 x4 - i0)^(-2-eps)).
     Box_E = cG (2/eps^2)/(s t) [ (s-i0)^-eps F(a s) + (t-i0)^-eps F(a t) - (M-i0)^-eps F(a M) ],  a = (s + t - M)/(s t),
     F(z) = 2F1(1,-eps;1-eps;z) = 1 - Sum_(n>=1) eps^n Li_n(z)   (the M4 -> 0 limit of the two-mass-easy box, item 190);
   an argument r > 1 is taken on the side r - i delta Sum_j dr/dE_j (all E_j -> E_j - i delta, item 191(a)).
   Independent check (rho and z integrated exactly): Box_E = Gamma(2+eps) B(-eps,-eps)/(-1-eps) Int_0^1 dy
     [(y s - i0)^(-1-eps) - (y M + (1-y) t - i0)^(-1-eps)]/(y (s - M) - (1-y) t). *)
obPw[x_, p_] := If[x > 0, x^p, (-x)^p Exp[-I Pi p]];   (* (x - i0)^p, x real *)
obArgs[{s_, t_, M_}] := Module[{a = (s + t - M)/(s t), rf, sides},
   rf = {(S + T - Mm)/T, (S + T - Mm)/S, (S + T - Mm) Mm/(S T)};
   sides = Table[With[{r = f /. {S -> s, T -> t, Mm -> M}, ds = (D[f, S] + D[f, T] + D[f, Mm]) /. {S -> s, T -> t, Mm -> M}},
      If[r > 1 && ds == 0, Print["x147: argument ", r, " > 1 with no side"]; Return[$Failed, Module]]; {r, If[r > 1, -Sign[ds], 0]}], {f, rf}];
   {a, sides}];
(* Li_n(r + I sd 0), r > 1: Re Li_n(r) + I sd Pi Log[r]^(n-1)/(n-1)!  (an offset at the precision limit is silently dropped) *)
obLi[n_, {r_, sd_}, wp_] := If[sd == 0, N[PolyLog[n, r], wp], N[Re[PolyLog[n, N[r, 2 wp]]] + I sd Pi Log[r]^(n - 1)/(n - 1)!, wp]];
obSeries[pt : {s_, t_, M_}, K_, wp_:50] := obSeries[pt, K, wp] = Module[{ag = obArgs[pt], cG, Fz, ex},
   If[ag === $Failed, Return[$Failed, Module]];
   cG = Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps];
   Fz[sd_] := 1 - Sum[eps^n obLi[n, sd, wp], {n, 1, K + 1}];
   ex = cG (2/eps^2)/(s t) (obPw[s, -eps] Fz[ag[[2, 1]]] + obPw[t, -eps] Fz[ag[[2, 2]]] - obPw[M, -eps] Fz[ag[[2, 3]]]);
   Chop[Expand[N[Normal[Series[ex, {eps, 0, K - 2}]], wp]], 10^-(wp - 5)]];
obFixed[pt : {s_, t_, M_}, ev_, wp_:30] := Module[{ag = obArgs[pt], F2},
   (* F(r + I sd 0) = Re F(r) - I sd Pi eps r^eps for r > 1 (disc F = -2 Pi I eps r^eps) *)
   F2[{r_, sd_}] := If[sd == 0, Hypergeometric2F1[1, -ev, 1 - ev, N[r, 2 wp]], Re[Hypergeometric2F1[1, -ev, 1 - ev, N[r, 2 wp]]] - I sd Pi ev N[r, 2 wp]^ev];
   N[Gamma[1 + ev] Gamma[1 - ev]^2/Gamma[1 - 2 ev] (2/ev^2)/(s t) (obPw[s, -ev] F2[ag[[2, 1]]] + obPw[t, -ev] F2[ag[[2, 2]]] - obPw[M, -ev] F2[ag[[2, 3]]]), wp]];
obDirect[{s_, t_, M_}, ev_] := Module[{al, be, pts},
   al[y_] := y (s - M) - (1 - y) t; be[y_] := y M + (1 - y) t;
   pts = Union[Select[{t/(s - M + t), t/(t - M)}, NumericQ[#] && 0 < # < 1 &]];
   Gamma[2 + ev] Gamma[-ev]^2/Gamma[-2 ev]/(-1 - ev) NIntegrate[(obPw[y s, -1 - ev] - obPw[be[y], -1 - ev])/al[y], Evaluate[Join[{y, 0}, pts, {1}]],
     WorkingPrecision -> 30, PrecisionGoal -> 15, MaxRecursion -> 30]];
(* production eps-series from the 1-fold representation (no cut sides to choose: -i0 only in Log[X - i0] of real X):
     Box_E = Gamma(2+eps) Gamma(-eps)^2/Gamma(-2eps)/(-1-eps) I(eps),  I = Int_0^1 dy [(y s-i0)^p - (be-i0)^p]/al(y),  p = -1-eps,
     al(y) = y (s-M+t) - t, al0 = -t, be(y) = y M + (1-y) t, zero of be at yb = t/(t-M), alb = al(yb).  Both non-integrable points
     (y = 0 and, if 0 < yb < 1, y = yb) are subtracted exactly:
     I = (s-i0)^p/(-eps al0) - [(M-i0)^-eps - (t-i0)^-eps]/(-eps (M-t) alb) + Int_0^1 R,
     R = (y s-i0)^p (1/al - 1/al0) - (be-i0)^p (1/al - 1/alb)   (second subtraction only if 0 < yb < 1),
   expanded with (X-i0)^p = (1/X) Sum_k (-eps)^k lg(X)^k/k!, lg = Log(X - i0).  R is regular at al = 0 (y s = be there), at y = 0 and at yb. *)
obLg[x_] := If[x > 0, Log[x], Log[-x] - I Pi];
obSeries1[pt : {s_, t_, M_}, K_, wp_:60] := obSeries1[pt, K, wp] = Module[{al, be, al0 = -t, yb, sb, alb, pts, Ik, Iser, pref},
   al[y_] := y (s - M + t) - t; be[y_] := y M + (1 - y) t;
   yb = If[M == t, None, t/(t - M)]; sb = NumericQ[yb] && 0 < yb < 1; alb = If[sb, al[yb], 0];
   If[sb && alb == 0, Print["x147: al(yb) = 0"]; Return[$Failed, Module]];
   pts = Union[Select[{t/(s - M + t), yb}, NumericQ[#] && 0 < # < 1 &]];
   Ik = Table[NIntegrate[(-1)^k/k! (obLg[y s]^k/(y s) (1/al[y] - 1/al0) - obLg[be[y]]^k/be[y] (1/al[y] - If[sb, 1/alb, 0])), Evaluate[Join[{y, 0}, pts, {1}]],
       WorkingPrecision -> wp, PrecisionGoal -> wp - 20, AccuracyGoal -> wp - 20, MaxRecursion -> 60], {k, 0, K}];
   Iser = Exp[(-1 - eps) obLg[s]]/(-eps al0) - If[sb, (Exp[-eps obLg[M]] - Exp[-eps obLg[t]])/(-eps (M - t) alb), 0] + Sum[eps^k Ik[[k + 1]], {k, 0, K}];
   pref = Gamma[2 + eps] Gamma[-eps]^2/Gamma[-2 eps]/(-1 - eps);
   Chop[Expand[N[Normal[Series[pref Iser, {eps, 0, K - 2}]], wp - 20]], 10^-(wp - 25)]];
