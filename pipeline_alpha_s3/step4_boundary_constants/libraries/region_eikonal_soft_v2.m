(* x111_eikspec2 = x111_eikspec + type N2 (notes item 175, x111d_eikrec.py).  Soft theta: loop momenta u, w, n = u + w,
     Int (-u^2)^-au (-w^2)^-aw (-n^2)^-an (Delta_3 - 2 vX.u)^-cX (-2 vk.w)^-ck (-2 vp.n)^-cp,   vX, vk, vp lightlike at leading power.
   Schwinger: Gaussian exponent -[aw bX bp QXp + au bk bp Qkp + an bX bk QXk]/U - bX Delta_3 (each eikonal pair weighted by the alpha of
   the opposite line), QXp = 2 vX.vp, Qkp = 2 vk.vp, QXk = -2 vX.vk (u, w opposite in their common loop).  Then bp, bk = t bX, the alpha
   scale, bX, t, and the simplex Int x^(b-1) U^-g = Prod Gamma(g - b)/Gamma(g) (x -> 1/y).  With S' = au + aw + an - d, A = cX + ck + cp + 2 S':
     Gamma(-S'-cp) Gamma(A) Gamma(S'+ck+cp) Gamma(-S'-ck) Gamma(d/2-au+ck+cp+2S') Gamma(d/2-aw-ck) Gamma(d/2-an-cp)
       / (Gamma(au) Gamma(aw) Gamma(an) Gamma(cX) Gamma(ck) Gamma(cp) Gamma(d/2+S')) (Delta_3 - i0)^-A QXk^(S'+cp) QXp^(S'+ck) Qkp^(-S'-ck-cp).
   Checks: homogeneity in vk, vp, (vX, Delta) and dimension; symmetric under (w, k) <-> (n, p); zero for ck, cp or cX = 0 (scaleless). *)
Get[odir <> "region_eikonal_soft_v1.m"];
DownValues[eikTermB] = DownValues[eikTerm] /. eikTerm -> eikTermB; Clear[eikTerm];
eikTerm[rec_] := If[rec["type"] =!= "N2", eikTermB[rec],
   Module[{hard = Times @@ (#[[1]]^-#[[2]] & /@ rec["hard"]), au, aw, an, cX = rec["cX"], vX = rec["vX"], dw = eikDirs[rec["eikw"]], dn = eikDirs[rec["eikn"]],
     ck, cp, vk, vp, Sp, A},
    {au, aw, an} = rec["quad"];
    If[Length[dw] != 1 || Length[dn] != 1, AppendTo[eikWhy, "N2: eikonal directions " <> ToString[{Length[dw], Length[dn]}]]; Return[None, Module]];
    {vk, ck} = dw[[1, 1 ;; 2]]; {vp, cp} = dn[[1, 1 ;; 2]];
    Sp = au + aw + an - dd; A = cX + ck + cp + 2 Sp;
    {-A, {rec["sign"] hard dw[[1, 3]] dn[[1, 3]] Gamma[-Sp - cp] Gamma[A] Gamma[Sp + ck + cp] Gamma[-Sp - ck] Gamma[d2 - au + ck + cp + 2 Sp] Gamma[d2 - aw - ck] *
       Gamma[d2 - an - cp]/(Gamma[au] Gamma[aw] Gamma[an] Gamma[cX] Gamma[ck] Gamma[cp] Gamma[d2 + Sp]) pw[-2 dM[vX, vk], Sp + cp] pw[2 dM[vX, vp], Sp + ck] *
       pw[2 dM[vk, vp], -Sp - ck - cp], None}}]];
