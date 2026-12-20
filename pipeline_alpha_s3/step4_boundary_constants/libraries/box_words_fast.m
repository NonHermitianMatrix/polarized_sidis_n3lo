(* box_words_fast.m = x167 with the replacement applied to the named functions. x167_b2fast.m (2026-12-08, notes item 203(b)): word coefficients of the triangle and box words (t3f3, t3u, t3v, b2BW, b2Wnc, b2W)
   and of t3Series are polynomials in endpoint GPL constants G1[..], Pi, logs and radicals with rational coefficients (no radical
   in any denominator: F86 box line, 1341 coefficients at weight 4).  gclean = Map[Together] on them took 59 s at weight 4 against
   0.02 s for Expand, and weight 5 did not finish in 1.5 h (OOM in F86, F40, F91).  gcleanE uses Expand where a coefficient is free of
   eps and x, Together otherwise; both are exact rewrites, zero detection is the same for such polynomials.  Load after bubble_words_fix.m. *)
gcleanE[p_Association] := Select[Map[If[FreeQ[#, eps | x], Expand[#], Together[#]] &, p], # =!= 0 &];
Scan[Function[f, With[{g = f}, DownValues[g] = DownValues[g] /. gclean -> gcleanE], HoldAll], Unevaluated[{t3f3, t3u, t3v, b2BW, b2Wnc, b2W, t3Series}]];   (* x167b: DownValues is HoldAll, x167 replaced in the loop symbol only *)
Print["x167_b2fast: gcleanE in ", Select[{t3f3, t3u, t3v, b2BW, b2Wnc, b2W, t3Series}, ! FreeQ[DownValues[#], gcleanE] &]];
