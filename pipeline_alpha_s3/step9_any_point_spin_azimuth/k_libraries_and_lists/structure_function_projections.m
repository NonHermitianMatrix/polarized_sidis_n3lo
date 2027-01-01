(* structure_function_projections.m: From the photon tensor to the structure functions. *)
(* structure_function_projections.m (2026-12-28): photon-nucleon structure functions from the projections of the partonic tensor W^(mu nu), Q = 1.
   Frame: q = -Z, p = (T + Z)/(2 xh), k = b T + (b - zh) Z + P X;  xh = 1/(1+s), zh = (1+s+t-s23)/(1+s), b = zh - (1+t)/2, P^2 = zh (zh - 1 - t), P/zh = qT = Sqrt[mv].
   Current conservation: only T, X, Y components.  W_TT = 4 xh^2 R_PP,  W_TX = (2 xh R_PK - b W_TT)/P,  W_XX = (R_KK - 2 b P W_TX - b^2 W_TT)/P^2,
   W_XX + W_YY = W_TT - R_G.   Lepton l = (1/2)(cosh T + sinh n - Z), cosh = 2/y - 1, n = X cos(phi) + Y sin(phi):
     L.W ~ F_T + e F_L + Sqrt[2 e (1+e)] cos(phi) F_cos + e cos(2 phi) F_cos2 + lam [ Sqrt[1-e^2] F_LL + Sqrt[2 e (1-e)] cos(phi) F_LLcos ],
     F_T = W_XX + W_YY,  F_L = 2 W_TT,  F_cos = 2 W_TX,  F_cos2 = W_XX - W_YY   (conventions of Bacchetta et al. 0803.0227),
     F_LL = sg W_[XY],  F_LLcos = sg W_[TY],  W_[AY] = R_E./Sqrt[mv]:  e1 = p -> T/(2 xh),  e1 = k -> b T + P X.
   sfS[{G, PP, PK, KK}] and sfA[{EP, EK}] at given s, t, s23.  F1 = F_T/2, F2 = xh (F_T + F_L). *)
zfr[s_, t_, s23_] := Module[{xh = 1/(1 + s), zh = (1 + s + t - s23)/(1 + s), b}, b = zh - (1 + t)/2; {xh, zh, b, zh (zh - 1 - t)}];
sfS[{g_, pp_, pk_, kk_}, {s_, t_, s23_}] := Module[{xh, zh, b, P2, tt, txP, xx}, {xh, zh, b, P2} = zfr[s, t, s23];
   tt = 4 xh^2 pp; txP = 2 xh pk - b tt; xx = (kk - 2 b txP - b^2 tt)/P2;
   <|"FT" -> tt - g, "FL" -> 2 tt, "Fcos" -> 2 txP/Sqrt[P2], "Fcos2" -> 2 xx - (tt - g)|>];
sfA[{ep_, ek_}, {s_, t_, s23_}] := Module[{xh, zh, b, P2}, {xh, zh, b, P2} = zfr[s, t, s23];
   <|"FLL" -> sgE (ek - 2 xh b ep) zh/P2, "FLLcos" -> sgE 2 xh ep zh/Sqrt[P2]|>];
