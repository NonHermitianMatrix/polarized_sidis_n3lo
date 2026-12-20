(* x202b_carry (2026-12-14, notes item 239(f)) = x202 + Jordan classes: the class matrix G_lam (G' = A G - G J/y, J = JlE) is carried,
   W_lam = P_0 Bl[lam] when pP = 0; check R' W = W J.  (pP > 0 with a Jordan class: not implemented.)
   x202_carry (2026-12-14, notes item 239): step 4 carried from the Kira basis (_sl) to the numerator basis (_slnb), item 237(d).
   Old: M_S = Do Bal y^(lam eps) G_lam,  Do = diag(1/c_b0) T,  G_lam = Sum_j U_j y^j c_lam,  U_0 = Bl[lam]  (x166q, semisimple classes).
   New: M'_S = A M_S (x195),  M'_S = Dn y^(lam eps) g'_lam,  Dn = diag(1/c'_b0) T'  (frame x152e on _slnb, no balance).
   So g'_lam = P G_lam,  P = Dn^-1 A Do Bal  (rational in y, eps).  With P = Sum_(k >= -pP) P_k y^k at y = 0:
     g'_lam(0) = W_lam c_lam,  W_lam = Sum_(j = 0..pP) P_(-j) U_j;   holomorphy: Sum_j P_(-j-k) U_j = 0 for k = 1..pP;   R' W = lam eps W.
   U_j (j >= 1) from the old balanced frame Ah = Bal^-1 (Mo Bal - Bal') = R/y + Sum_i A_i y^i:  (j + lam eps - R) U_j = Sum_(i<j) A_i U_(j-1-i),
   solved as eps-Laurent series with (j - R_0)^-1 (R_0 nilpotent).  All eps series carry their exact order {lo, e, coefficients}.
   Output Kfam/<fam>_slnb_c166q.m: c, G1, IW, IWB, lams, JlE of the old file; Bl -> eps^-sh W (sh = lowest eps power of W), "shift" -> sh,
   "kmaxc" = the highest c order for which eps^-sh W is exact, Bal -> 1.  The transport (x200c) then runs on the new frame.
   usage: x202_carry.wls <fam> *)
$HistoryLength = 0; t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]];
kf[x_] := odir <> "Kfam/" <> fam <> x;
gfo = Get[kf["_sl_gframe.m"]]; gfn = Get[kf["_slnb_gframe.m"]]; b0o = Get[kf["_sl_b0.m"]]; b0n = Get[kf["_slnb_b0.m"]];
nb = Get[kf["_sl_nb.m"]]; cf = Get[kf["_sl_c166q.m"]];
n = Length[gfo["M"]];
If[gfo["S"] =!= Range[n] || gfn["S"] =!= Range[n] || Length[gfn["M"]] =!= n || Dimensions[nb["A"]] =!= {n, n}, Print["subsystems differ"]; Exit[2]];
If[gfn["pole0"] > 1, Print["new frame not Fuchsian at s23 = 0"]; Exit[2]];
If[! SubsetQ[{s23, eps}, Variables[{nb["A"], gfn["T"], gfo["T"]}]], Print["unexpected variables ", Variables[{nb["A"], gfn["T"], gfo["T"]}]]; Exit[2]];
lams = cf["lams"]; Bl = cf["Bl"]; kmin = cf["kmin"]; kmax = kmin + Length[cf["c"]] - 1;
jord = ! AllTrue[lams, AllTrue[Flatten[Together[cf["JlE"][#] - # eps IdentityMatrix[Length[cf["JlE"][#]]]]], # === 0 &] &];
Bal = cf["Bal"] /. y -> s23; balQ = Bal =!= IdentityMatrix[n];
stamp[fam, ": ", n, " masters; classes ", Thread[lams -> (Length[First[Bl[#]]] & /@ lams)], "; c at eps^", kmin, " .. eps^", kmax, "; old balance ", balQ,
  "; replaced masters ", Length[nb["choice"]]];
(* ---- P = Tn^-1 diag(c') A diag(1/c) To Bal by block forward substitution on the blocks of the new frame ---- *)
Tn = gfn["T"]; bl = gfn["blocks"];
Y = Together[DiagonalMatrix[b0n["c"]] . nb["A"] . DiagonalMatrix[1/b0o["c"]] . gfo["T"] . Bal];
dep = Flatten[Table[If[a =!= b && Union[Flatten[Tn[[bl[[a]], bl[[b]]]]]] =!= {0}, b -> a, Nothing], {a, Length[bl]}, {b, Length[bl]}]];
If[! AcyclicGraphQ[Graph[Range[Length[bl]], dep]], Print["new frame T not block triangular"]; Exit[2]];
P = ConstantArray[0, {n, n}];
Do[With[{ia = bl[[a]], pre = Select[Range[Length[bl]], MemberQ[dep, # -> a] &]},
   P[[ia]] = Together[Inverse[Tn[[ia, ia]]] . (Y[[ia]] - Sum[Tn[[ia, bl[[c]]]] . P[[bl[[c]]]], {c, pre}])]],
  {a, TopologicalSort[Graph[Range[Length[bl]], dep]]}];
stamp["P formed; leaves ", LeafCount[P]];
With[{sub = {s23 -> 2/7, eps -> 3/17}}, If[Union[Flatten[(Tn /. sub) . (P /. sub) - (Y /. sub)]] =!= {0}, Print["P check failed"]; Exit[2]]];
val[x_, v_] := If[x === 0, Infinity, With[{t = Together[x]}, Exponent[Numerator[t], v, Min] - Exponent[Denominator[t], v, Min]]];
pP = Max[0, -Min[Map[val[#, s23] &, Flatten[P]]]];
stamp["pole order of P at s23 = 0: ", pP, "; Jordan classes ", jord];
If[jord && pP > 0, Print["Jordan class with pP > 0: not implemented"]; Exit[3]];
(* ---- eps-Laurent arithmetic: ls = {lo, e, {X_lo, .., X_e}} (exact through eps^e) ---- *)
Htop = kmax - kmin + 4;
lsOf[X_, hi_] := Module[{lo = Min[Append[Map[val[#, eps] &, Flatten[X]], hi + 1]], dp = Length[Dimensions[X]]},
   If[lo > hi, Return[{0, Htop + 8, {0 X}}]];
   {lo, hi, Transpose[Map[If[# === 0, ConstantArray[0, hi - lo + 1], With[{sr = Expand[Normal[Series[#, {eps, 0, hi}]]]}, Table[Coefficient[sr, eps, m], {m, lo, hi}]]] &,
      X, {dp}], RotateLeft[Range[dp + 1]]]}];
lsr[X_, ks_] := Module[{tab = Map[If[# === 0, ConstantArray[0, Length[ks]], With[{sr = Normal[Series[#, {s23, 0, Max[ks]}]]}, Table[Together[Coefficient[sr, s23, k]], {k, ks}]]] &, X, {2}]},
   Transpose[tab, {2, 3, 1}]];   (* Laurent coefficients at s23 = 0, one Series per entry *)
lsCo[s_, m_] := If[m < s[[1]] || m > s[[1]] + Length[s[[3]]] - 1, 0 s[[3, 1]], s[[3, m - s[[1]] + 1]]];
lsDot[a_, b_] := Module[{lo = a[[1]] + b[[1]], e = Min[a[[2]] + b[[1]], b[[2]] + a[[1]], Htop + 8]},
   If[e < lo, Print["truncation too low (raise Htop)"]; Exit[2]];
   {lo, e, Table[Sum[lsCo[a, k] . lsCo[b, m - k], {k, a[[1]], m - b[[1]]}], {m, lo, e}]}];
lsAdd[a_, b_] := Module[{lo = Min[a[[1]], b[[1]]], e = Min[a[[2]], b[[2]]]}, {lo, e, Table[lsCo[a, m] + lsCo[b, m], {m, lo, e}]}];
(* ---- old Taylor coefficients U_j, j <= pP ---- *)
U = Association[];
If[pP > 0,
  Module[{Ah, Rr, Ai, Rp, inv, qmax},
   Ah = If[balQ, Together[Inverse[Bal] . (gfo["M"] . Bal - D[Bal, s23])], gfo["M"]];
   If[Min[Map[val[#, s23] &, Flatten[Ah]]] < -1, Print["old balanced frame not Fuchsian"]; Exit[2]];
   Ai = lsr[Ah, Range[-1, pP - 1]]; Rr = First[Ai]; Ai = Table[lsOf[Ai[[i + 2]], Htop + 6], {i, 0, pP - 1}];
   If[! AllTrue[lams, Union[Flatten[Together[Rr . Bl[#] - # eps Bl[#]]]] === {0} &], Print["old residue: R Bl != lam eps Bl"]; Exit[2]];
   If[Min[Map[val[#, eps] &, Flatten[Rr]]] < 0, Print["residue has eps poles"]; Exit[2]];
   Rp = lsOf[Rr, Htop + 6 + 4 pP];
   stamp["old frame at 0: eps orders of A_i from ", Ai[[All, 1]], "; residue from eps^", Rp[[1]]];
   Do[Module[{U0 = lsOf[Bl[l], Htop + 6 + 4 pP], Ul = {}},
      Ul = {U0};
      Do[Module[{Sj = Fold[lsAdd, Table[lsDot[Ai[[i + 1]], Ul[[j - i]]], {i, 0, j - 1}]], inv = Inverse[j IdentityMatrix[n] - lsCo[Rp, 0]], co = {}, lo, e},
         lo = Sj[[1]]; e = Sj[[2]];
         Do[AppendTo[co, inv . (lsCo[Sj, m] - l If[m - 1 >= lo, co[[m - lo]], 0 lsCo[Sj, lo]] +
               Sum[If[m - p >= lo, lsCo[Rp, p] . co[[m - p - lo + 1]], 0], {p, 1, m - lo}])], {m, lo, e}];
         AppendTo[Ul, {lo, e, co}]], {j, 1, pP}];
      U[l] = Ul], {l, lams}]],
  Do[U[l] = {lsOf[Bl[l], Htop + 6]}, {l, lams}]];
(* ---- W = Sum_j P_(-j) U_j, holomorphy, eigen-check against the new residue ---- *)
PL = lsOf[#, Htop + 6 + 4 pP] & /@ lsr[P, Range[-pP, 0]];   (* PL[[k + pP + 1]] = P_k *)
Rn = First[lsr[gfn["M"], {-1}]];
stamp["Laurent coefficients of P at 0: eps orders from ", PL[[All, 1]]];
out = Association[]; ok = True;
Do[Module[{W, Z, ew, chk},
   W = Fold[lsAdd, Table[lsDot[PL[[-j + pP + 1]], U[l][[j + 1]]], {j, 0, pP}]];
   Do[Z = Fold[lsAdd, Table[lsDot[PL[[-j - k + pP + 1]], U[l][[j + 1]]], {j, 0, pP - k}]];
    If[Union[Flatten[Z[[3]]]] =!= {0}, ok = False; Print["class ", l, ": y^-", k, " coefficient of P G not zero: new frame needs a balance at 0"]], {k, 1, pP}];
   chk = lsDot[lsOf[Rn, Htop + 6], W]; chk = lsAdd[chk, With[{wj = lsDot[W, lsOf[cf["JlE"][l], Htop + 6]]}, {wj[[1]], wj[[2]], -wj[[3]]}]];
   If[Union[Flatten[chk[[3]]]] =!= {0}, ok = False; Print["class ", l, ": new residue R' W != W J"]];
   out[l] = W; stamp["class ", l, ": W from eps^", W[[1]], " exact through eps^", W[[2]], "; non-zero rows ", Count[Map[Union[Flatten[#]] =!= {0} &, Transpose[W[[3]], {3, 1, 2}]], True]]],
  {l, lams}];
If[! ok, Exit[3]];
sh = Min[Table[out[l][[1]], {l, lams}]];
kmaxc = Min[kmax, kmin + Min[Table[out[l][[2]], {l, lams}]] - sh];
BlN = Association[Table[l -> Sum[eps^(m - sh) lsCo[out[l], m], {m, sh, out[l][[2]]}], {l, lams}]];
Put[<|"c" -> cf["c"], "kmin" -> kmin, "kmaxc" -> kmaxc, "shift" -> sh, "lams" -> lams, "Bl" -> BlN, "JlE" -> cf["JlE"], "Bal" -> IdentityMatrix[n],
   "G1" -> cf["G1"], "IW" -> cf["IW"], "IWB" -> cf["IWB"], "pP" -> pP|>, kf["_slnb_c166q.m"]];
stamp["done: shift ", sh, "; g' exact through eps^", kmaxc + sh, " (old c through eps^", kmax, ")"];
