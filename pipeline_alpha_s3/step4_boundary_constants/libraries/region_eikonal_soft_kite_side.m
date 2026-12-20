(* region_eikonal_soft_kite_side.m (2026-12-14, notes item 241) = x166_eikspec3 (loaded before) + lambda = -4 type N5, the soft kite with side content
   (recipes x111i_eikrec.py, allch_e/eik_recipes_g3.txt).  Soft u, K = u + w quadratic (unit), w: one Delta-line (-s - 2 v3.w) and two
   eikonals.  Schwinger, x -> 1/x: Gamma(1-eps)^2 [(J_u - J_w)^2]^(-1+eps) [(J_w + J_K)^2]^(-1+eps); delta scale Gamma(1+4eps); rescaling:
     S = sign hard Gamma(1-eps)^2 Gamma(1+4eps) R (P-i0)^(-2-2eps) (Bk-i0)^(2eps) (Bp-i0)^(2eps) (-s-i0)^(-1-4eps),
   N5a (two eikonals on u, minus them on w):  R_a = Int dA dB g^(-1+eps) Int_0^A Int_0^B g^(-1+eps),  g = (1+a)(1+b) - 1;
     integration by parts and the 3F2 at unit argument summed by -d/db B(b, 1-a):
     R_a = [Gamma(-2eps) Gamma(1+2eps) (2 psi(1+eps) - 2 psi(-eps) - psi(1) + psi(-2eps)) - Gamma(-eps)^2 Gamma(1+eps)^2/2]/eps^2;
   N5b (one eikonal on u, one on K; on w minus the u one and the K one):  R_b = Gamma(-2eps) Gamma(1+2eps) (psi(1) - psi(-2eps))/eps^2.
   Checks: R_a against (1/eps^2) Int_0^1 (-ln y) y^(-1-2eps) (1-y)^(-1+eps) 2F1(-eps,-eps;1-eps;y) (from the double series) and R_b against
   its 2D form, 1e-13 at eps = -3/10; the chain without the u-eikonal equals the N1g route (inner bubble, then Jform) exactly. *)
n5R["a"] = (Gamma[-2 eps] Gamma[1 + 2 eps] (2 PolyGamma[0, 1 + eps] - 2 PolyGamma[0, -eps] - PolyGamma[0, 1] + PolyGamma[0, -2 eps]) -
     Gamma[-eps]^2 Gamma[1 + eps]^2/2)/eps^2;
n5R["b"] = Gamma[-2 eps] Gamma[1 + 2 eps] (PolyGamma[0, 1] - PolyGamma[0, -2 eps])/eps^2;
Print["x207_eikspec4: N5 loaded"];
DownValues[eikTermN5] = DownValues[eikTerm] /. eikTerm -> eikTermN5; Clear[eikTerm];
eikTerm[rec_] := If[rec["type"] =!= "N5", eikTermN5[rec],
   Module[{hard = Times @@ (#[[1]]^-#[[2]] & /@ rec["hard"])},
    {-1 - 4 eps, {rec["sign"] hard Gamma[1 - eps]^2 Gamma[1 + 4 eps] n5R[rec["var"]] pw[rec["P"], -2 - 2 eps] pw[rec["Bk"], 2 eps] pw[rec["Bp"], 2 eps], None}}]];
