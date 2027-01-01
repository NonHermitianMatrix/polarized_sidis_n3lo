(* solve_f12_on_path_more_digits.wls: Integrals of F12 on the path, for a run with more digits. *)
(* solve_f12_on_path_more_digits.wls (2026-12-26) = solve_family_to_point.wls with three more values of the env X517_PART, for integrals along the path:
     A1 : transport of the IMAGINARY PART of the boundary at nn nodes (the matrices are real on the segment, so on real pieces this
          is Im h; on a detour around an apparent zero it is the analytic continuation of Im h), with the values at all nodes;
     A2 : the same at 3 nn/4 nodes;      R : the same for the response boundary, at 3 nn/4 nodes.
   Each writes Kfam/<F>_nodes517_<pt>[.btag].<part>.wxf: per piece of the path x0, x1, the nodes tau in [0, 1] (lam = x0 +
   (x1 - x0) tau), the weights wE of the integral over tau, and the values <|{master index, eps order} -> list over the nodes|>;
   also the end values.  Nothing else is changed; without these values of X517_PART the script is solve_family_to_point.wls. *)
(* solve_family_to_point.wls (2026-12-25) = x517e_eval.wls with the node series cleared after each piece of the path: the memory no longer grows
   with the number of pieces.  Same arguments, same output. *)
(* x517e_eval (2026-12-23) = x517c_eval with (1) the segment matrices of x516 preferred to the symbolic files, (2) the three transports
   (nn nodes, 3 nn/4 nodes, response) as three processes (env X517_PART, see the comment there).  Same arguments and output.
   x517c_eval (2026-12-23) = x517b_eval reading the matrices B_t, B_s, B_s23 SYMBOLIC in (s, t, s23, d) (kf/<F>/K_d{t,s,y}E_st4.txt of
   y02_st4.sh) when they exist: the restriction to the segment is then done here and no reduction or reconstruction per point is needed.
   usage: x517c_eval.wls <F> <s1> <t1> <y1> [nn = 64] [digits = 60] [htop = 3] [cmpSide = -1] [btag | none] *)
(* x517b_eval (2026-12-23) = x517_eval with (1) 9th argument btag: the boundary is read from Kfam/<F><suf>_tr200.m.<btag> when that file
   exists (high-precision boundary of round1_transport_coefficients.sh, e.g. hp100), else as before (.v240, then the plain file), and the output is then
   Kfam/<F>_ev517_<pt>.<btag>.m; (2) the base point itself allowed (no transport: masters = Dm . ht).
   usage: x517b_eval.wls <F> <s1> <t1> <y1> [nn = 64] [digits = 60] [htop = 3] [cmpSide = -1] [btag | none] *)
(* x517_eval (2026-12-23, notes 245(i)): masters at a GENERAL point (s1, t1, s23 = y1) = x512_eval with the third direction:
   h(s1, t1, y1) = Pexp Int_0^1 [(s1 - 3) B_s + (t1 + 1/2) B_t + (y1 - 1/3) B_y] dlam . Dm . ht_E on the straight segment from the base
   point (3, -1/2, 1/3); matrices on the segment from x516 (kf/<F>/K_d{t,s,y}E_L<pt>.txt, variables lam, d).  Boundary, frame, linear
   response, two-sided passage of real zeros, accuracy by node-number difference as x509.  Precision: arguments nn and digits.
   Output Kfam/<F>_ev517_<pt>.m.   usage: x517_eval.wls <F> <s1> <t1> <y1> [nn = 64] [digits = 60] [htop = 3] [cmpSide = -1] *)
(* x512_eval (2026-12-23) = x509_eval reading the matrices already restricted to the segment (x496: kf/<F>/K_dtE_L<pt>.txt, K_dsE_L<pt>.txt),
   for families whose symbolic (s,t,d) reconstruction is not finished; same output Kfam/<F>_ev507_<pt>.m. *)
(* x509_eval (2026-12-23) = x507_eval + 7th argument cmpSide (default -1): side of the real zeros in the comparison run.  cmpSide = 1:
   both runs pass above (Im lam > 0); for a family with a true branch surface on the segment the main run is then the s23 + i0
   continuation (surface g = s^2 (t+1) + 4 (s t + s23), dg/ds23 > 0, g increasing along the segment) and err is the node-number difference.
   usage: x509_eval.wls <F> <s1> <t1> [nn = 64] [digits = 60] [htop = 3] [cmpSide = -1] *)
(* x507_eval (2026-12-23, notes 245(i)) = x503_eval reading the SYMBOLIC matrices B_t(s,t,d), B_s(s,t,d) (kf/<F>/K_dtE_st.txt, K_dsE_st.txt of
   x506, s23 = 1/3) and restricting them to the segment in Mathematica: no reduction or reconstruction per point.  This is the evaluator of
   the transport form: h(s1,t1) = Pexp Int_0^1 [(s1 - 3) B_s + (t1 + 1/2) B_t] dlam . Dm . ht_E.  Output Kfam/<F>_ev507_<pt>.m.
   usage: x507_eval.wls <F> <s1> <t1> [nn = 64] [digits = 60] [htop = 3] *)
(* x503_eval (2026-12-23) = x500_eval with real zeros of the denominators on the segment passed on both sides (see the comment at "x503" below);
   same output file.  usage: x503_eval.wls <F> <s1> <t1> [nn = 64] [digits = 60] [htop = 3] *)
(* x500_eval (2026-12-23, notes item 245(i)) = x497_eval (straight segment, exact matrices) with the boundary taken in the FRAME.
   At the base point the masters are f = Dm . ht (x200u: Dm = Ainv diag(1/c) T Bal, exact in eps; ht known through eps^E, E = kmax + shift).
   Omega(s,t) = K(s,t) U(s,t) Dm ht is linear in ht, so with ht replaced by its known part ht_E (a Laurent polynomial) the error is
   w . O(eps^(E+1)), w = K U Dm: Omega is exact through E - P, P = pole order of the combined row w - PROVIDED no intermediate series
   is cut.  x497 cut the masters at eps^(E - pT) and lost further orders in the rescaling.  Here:
   (1) boundary = Dm . ht_E expanded through every order the transport uses (Dm exact), masters complete through eps^htop;
   (2) the order E - P is MEASURED by linear response: a second transport with the boundary Dm . (eps^(E+1) r), r a random complex
       vector (key "hp"); in the assembly the lowest order at which K . hp does not cancel is E + 1 - P.
   Leading boundary orders that vanish (below 10^-30 of the largest value) are dropped.
   Output Kfam/<F>_ev500_<pt>.m.  usage: x500_eval.wls <F> <s1> <t1> [nn = 64] [digits = 60] [htop = 3] *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/"; $MaxExtraPrecision = 4000; t0 = AbsoluteTime[];
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; {s1, t1, y1} = ToExpression /@ args[[2 ;; 4]];
{nn, wp, htop, cmpSide} = MapIndexed[If[Length[args] >= 4 + #2[[1]], ToExpression[args[[4 + #2[[1]]]]], #1] &, {64, 60, 3, -1}];
btag = If[Length[args] >= 9 && args[[9]] =!= "none", args[[9]], ""];
disc = Get[odir <> "Kfam/" <> fam <> "_sl_disc.m"]; idx = disc["Idx"]; ms = disc["Masters"]; n = Length[idx];
pos = Association[Thread[ms -> Range[n]]]; rpos = Association[Thread[idx -> Range[n]]];
pT = StringReplace[StringRiffle[ToString[InputForm[#]] & /@ {s1, t1, y1}, "_"], {"/" -> "o", "-" -> "m"}];
wts = {t1 + 1/2, s1 - 3, y1 - 1/3};
(* x517c: the symbolic matrices in (s, t, s23, d) of y02_st4.sh if all three exist, else the matrices on the segment of x516 *)
(* x517e: the matrices on the segment (x516, from the saved traces) come first when all three exist: reading them takes 1-20 s, while
   restricting the symbolic files here takes 15-35 s per MB (measured: 188 MB 2942 s, 133 MB 4740 s; files up to 835 MB). *)
fls = With[{sy = odir <> "kf/" <> fam <> "/K_d" <> # <> "E_st4.txt" & /@ {"t", "s", "y"}, sg = odir <> "kf/" <> fam <> "/K_d" <> # <> "E_L" <> pT <> ".txt" & /@ {"t", "s", "y"}},
   Which[AllTrue[sg, FileExistsQ], sg, AllTrue[sy, FileExistsQ], Print["matrices: symbolic in (s, t, s23, d)"]; sy, True, sg]];
If[wts === {0, 0, 0}, Print["the point is the base point: no transport, masters = boundary"]];
Do[If[wts[[q]] =!= 0 && ! FileExistsQ[fls[[q]]], Print["exact matrix file missing: ", fls[[q]]]; Exit[4]], {q, 3}];
(* entry -> <|"lo" -> lowest eps order, "n", "d" -> coefficient lists in eps (polynomials in the leg variable) from the lowest power on|> *)
readE[file_, rules_] := Module[{tab = ConstantArray[<||>, {n, n}]},
   Scan[Function[hx, Cases[hx, HoldPattern[Set[CO[DER[d1_, d2_, d3_], m_], e_]] :>
        With[{ev = Together[e /. rules /. d -> 4 - 2 eps], ri = Lookup[rpos, 100 d1 + 10 d2 + d3, 0], cj = Lookup[pos, m, 0]},
         If[ev =!= 0 && ri > 0 && cj > 0, Module[{nu = CoefficientList[Expand[Numerator[ev]], eps], de = CoefficientList[Expand[Denominator[ev]], eps], vn, vd},
            vn = LengthWhile[nu, # === 0 &]; vd = LengthWhile[de, # === 0 &];
            If[vn < Length[nu], tab[[ri, cj]] = <|"lo" -> vn - vd, "n" -> Drop[nu, vn], "d" -> Drop[de, vd]|>]]]], Infinity]],
    ReadList[file, Hold[Expression]]]; tab];
onLine = {s -> 3 + (s1 - 3) lam, t -> -1/2 + (t1 + 1/2) lam, s23 -> 1/3 + (y1 - 1/3) lam};
{Bt, Bs, By} = Table[If[wts[[q]] === 0, ConstantArray[<||>, {n, n}], readE[fls[[q]], onLine]], {q, 3}];
stamp[fam, ": ", n, " masters; exact matrices on the segment to ", {s1, t1, y1}, ": entries d/dt, d/ds, d/ds23 ", Count[Flatten[#], _?(# =!= <||> &)] & /@ {Bt, Bs, By}];
(* boundary: the point transport *)
(* same pick as the final point sum sum206_v10 (x206g: tag v240, forced _sl for F21, F37): _slnb if a numerator basis exists, then .v240 if present *)
suf = If[! MemberQ[{"F21", "F37"}, fam] && FileExistsQ[odir <> "Kfam/" <> fam <> "_sl_nb.m"] && FileExistsQ[odir <> "Kfam/" <> fam <> "_slnb_tr200.m"], "_slnb", "_sl"];
trn = odir <> "Kfam/" <> fam <> suf <> "_tr200.m"; trn = Which[btag =!= "" && FileExistsQ[trn <> "." <> btag], trn <> "." <> btag, FileExistsQ[trn <> ".v240"], trn <> ".v240", True, trn];
If[! FileExistsQ[trn], Print["no point transport ", trn]; Exit[3]];
trf = Get[trn]; r0 = trf["res"][1/3]; Print["boundary from ", FileNameTake[trn]];
(* f of x200u is Dm . ht with Ainv in Dm, i.e. the production basis of _sl_disc; the row order must be the same in both disc files *)
If[suf === "_slnb" && Get[odir <> "Kfam/" <> fam <> "_slnb_disc.m"]["Idx"] =!= idx, Print["_slnb and _sl discontinuity files differ in Idx"]; Exit[2]];
{hlo, hhi} = {trf["kmin"] + trf["shift"] - r0["pT"], trf["kmax"] + trf["shift"] - r0["pT"]}; fval = r0["f"];
S = If[suf === "_slnb", Range[n], Get[odir <> "Kfam/" <> fam <> "_sl_gframe.m"]["S"]];
If[Length[fval] =!= Length[S], Print["boundary rows ", Length[fval], " differ from the subsystem ", Length[S]]; Exit[2]];
(* the subsystem must be closed under both derivatives *)
outS = Complement[Range[n], S];
If[AnyTrue[Flatten[Table[{Bt[[i, j]], Bs[[i, j]], By[[i, j]]}, {i, S}, {j, outS}]], # =!= <||> &], Print["subsystem S not closed under d/ds, d/dt, d/ds23"]; Exit[2]];
nS = Length[S]; Bw = Select[Transpose[{wts, {Bt[[S, S]], Bs[[S, S]], By[[S, S]]}}], #[[1]] =!= 0 &];
(* path check and pieces *)
d0s = Union[Cases[Flatten[Bw[[All, 2]]], en_Association /; en =!= <||> :> en["d"][[1]]]];
facs = Union[Flatten[Map[Function[p, Select[FactorList[p][[All, 1]], ! FreeQ[#, lam] &]], d0s]]];
onPath = Select[facs, CountRoots[#, {lam, 0, 1}] > 0 &];
realZ = Union[Flatten[Map[Function[p, lam /. Solve[p == 0 && 0 <= lam <= 1, lam, Reals]], onPath]]];
If[MemberQ[realZ, 0 | 1], Print["denominator zero at an end point of the segment"]; Exit[5]];
roots = Flatten[Map[Function[p, lam /. NSolve[p == 0, lam, WorkingPrecision -> 40]], facs]];
(* x503: a real zero z on the segment is passed on a diamond z - rho -> z + I sg rho -> z + rho (vertices exact dyadic numbers, rho at most
   half the distance to the other zeros and to the end points): sg = +1 in the main run, sg = -1 in the comparison run, so the difference
   "err" of the two runs contains the monodromy around every real zero.  err ~ 10^-40: all of them are apparent (no branching of this
   solution), the value does not depend on the side.  err large: a branch surface is crossed, the target is in another cell. *)
zN = Sort[N[realZ, 40]];
rho = Table[2^Floor[Log2[Min[Join[{z, 1 - z}, Select[Abs[roots - z], # > 10^-20 &]]]/2]], {z, zN}];
zR = Table[Round[zN[[k]], rho[[k]]/1024], {k, Length[zN]}];
dist[r_, {x_, y_}] := With[{tq = Clip[Re[(r - x) Conjugate[y - x]]/Abs[y - x]^2, {0, 1}]}, Abs[r - (x + tq (y - x))]];
split[{x_, y_}] := If[roots === {} || Min[dist[#, {x, y}] & /@ roots] >= Abs[y - x] || Abs[y - x] < 2^-14, {{x, y}}, Join[split[{x, (x + y)/2}], split[{(x + y)/2, y}]]];
path[sg_] := Flatten[split /@ Select[Partition[Join[{0}, Flatten[Table[{zR[[k]] - rho[[k]], zR[[k]] + I sg rho[[k]], zR[[k]] + rho[[k]]}, {k, Length[zN]}]], {1}], 2, 1], #[[1]] =!= #[[2]] &], 1];
piecesU = path[1]; piecesD = If[zN === {}, piecesU, path[cmpSide]];
stamp["denominator factors ", Length[facs], ", zeros ", Length[roots], "; real zeros on the segment ", N[zN, 6], " (diamond radii ", N[rho, 3], "), factors ", InputForm[onPath],
  "; pieces ", Length[piecesU], " (shortest ", N[Min[Abs[#[[2]] - #[[1]]] & /@ piecesU], 3], ")"];
(* rescaling (Bellman-Ford over both legs) *)
ordm = Table[Min[99, Min[Lookup[#[[2, i, j]], "lo", 99] & /@ Bw]], {i, nS}, {j, nS}];
a = ConstantArray[0, nS]; Do[Do[If[ordm[[i, j]] < 99 && a[[i]] > a[[j]] + ordm[[i, j]], a[[i]] = a[[j]] + ordm[[i, j]]], {i, nS}, {j, nS}], {nS + 1}];
If[AnyTrue[Flatten[Table[If[ordm[[i, j]] < 99, a[[j]] - a[[i]] + ordm[[i, j]], 0], {i, nS}, {j, nS}]], # < 0 &], Print["negative cycle"]; Exit[1]];
(* boundary in the frame: f = Dm . ht_E through eps^hB, and the response boundary Dm . (eps^(E+1) r) *)
kfS[x_] := odir <> "Kfam/" <> fam <> suf <> x; gfr = Get[kfS["_gframe.m"]]; cfq = Get[kfS["_c166q.m"]];
If[gfr["S"] =!= S, Print["frame subsystem differs from S"]; Exit[2]];
r3 = {y -> 1/3, s23 -> 1/3};
Dm = Together[(If[suf === "_slnb", Get[odir <> "Kfam/" <> fam <> "_sl_nb.m"]["Ainv"], IdentityMatrix[nS]] /. r3) . DiagonalMatrix[1/(Get[kfS["_b0.m"]]["c"][[S]] /. r3)] . (gfr["T"] /. r3) . (cfq["Bal"] /. r3)];
eO = trf["kmin"] + trf["shift"]; eE = trf["kmax"] + trf["shift"]; htv = SetPrecision[r0["ht"], wp + 30];
If[Dimensions[Dm] =!= {nS, nS} || Length[htv] =!= nS, Print["frame dimensions ", Dimensions[Dm], " ", Length[htv], " differ from ", nS]; Exit[2]];
hB = htop - Min[a] + Max[a];
DmN = Map[If[# === 0, 0, N[Normal[Series[#, {eps, 0, hB - eO}]], wp + 30]] &, Dm, {2}];
bser[v_] := Table[With[{sr = Expand[DmN[[i]] . v]}, Table[Coefficient[sr, eps, o], {o, hlo, hB}]], {i, nS}];
fT = bser[Table[Sum[eps^(eO + q - 1) htv[[i, q]], {q, Length[htv[[i]]]}], {i, nS}]];
SeedRandom[Hash[fam]]; fP = bser[eps^(eE + 1) Table[RandomReal[{-1, 1}, WorkingPrecision -> wp] + I RandomReal[{-1, 1}, WorkingPrecision -> wp], {nS}]];
stamp["frame boundary: ht through eps^", eE, ", eps poles of Dm ", r0["pT"], "; rebuilt masters against the stored ones (orders ", hlo, "..", hhi, "): largest difference ",
  With[{q = Min[hhi, hB] - hlo + 1}, ScientificForm[N[Max[Abs[Flatten[fT[[All, 1 ;; q]] - fval[[All, 1 ;; q]]]]], 3], 3]], " (largest value ", N[Max[Abs[Flatten[fval]]], 3], ")"];
hl0 = hlo; hlo = With[{mx = Max[Abs[Flatten[fT]]]}, hl0 + LengthWhile[Range[hB - hl0 + 1], Max[Abs[fT[[All, #]]]] < 10^-30 mx && Max[Abs[fP[[All, #]]]] == 0 &]];
Kmin = hlo - Max[a]; Kmax = htop - Min[a]; mmax = Kmax - Kmin; exI = Table[Kmax + a[[i]], {i, nS}];
stamp["h orders ", hlo, "..", htop, " (boundary through ", hB, "); g orders ", Kmin, "..", Kmax, "; masters complete through ", MinMax[exI], "; rescaling ", a];
(* Chebyshev on tau in [0, 1]: first-kind nodes; cumulative integral matrix Q (from tau = 0) and end weights wE (to tau = 1) *)
cheb[m_] := Module[{th = N[Pi (2 Range[m] - 1)/(2 m), wp], xn, Cm, Tn, Ib, Q, wE},
   xn = Cos[th]; Cm = Table[(2/m) Cos[k th], {k, 0, m - 1}]; Cm[[1]] = Cm[[1]]/2;              (* values -> coefficients a_k *)
   (* integral of Sum a_k T_k from -1: coefficients c_k = (a_(k-1) - a_(k+1))/(2k), constant fixed by c(-1) = 0 *)
   Ib = ConstantArray[0, {m + 1, m}];
   Do[If[k - 1 >= 0, Ib[[k + 1, k]] += If[k - 1 == 0, 1, 1/2]/k]; If[k + 1 <= m - 1, Ib[[k + 1, k + 2]] -= 1/(2 k)], {k, 1, m}];
   Ib[[1]] = -Sum[(-1)^k Ib[[k + 1]], {k, 1, m}];
   Tn = Table[ChebyshevT[k, xn], {k, 0, m}];
   Q = Transpose[Tn] . Ib . Cm/2; wE = (Total[Ib] . Cm)/2;                                     (* tau = (1 + x)/2, d tau = dx/2 *)
   <|"tau" -> (1 + xn)/2, "Q" -> Q, "wE" -> wE|>];
dumpQ = False; nodeDump = {};
(* one piece: lam from x0 to x1, weighted exact matrices Bw = {{w, B}, ..}, boundary g0[[i, k - Kmin + 1]]; returns g at x1 *)
leg[xv_, x0_, x1_, g0_, m_] := Module[{ch = cheb[m], tau, xs, xsH, dx, ser, vB, A, G, units, ord, gr, bOf, lsf, res = ConstantArray[0, {nS, mmax + 1}], rhs},
   tau = ch["tau"]; dx = ConstantArray[N[x1 - x0, wp], m];
   xsH = With[{tH = N[(1 + Cos[Pi (2 Range[m] - 1)/(2 m)])/2, wp + 40]}, x0 + (x1 - x0) tH];
   (* eps series of entry (i, j) of matrix b at the nodes, orders lo .. lo + kk, by division at fixed precision wp + 40 *)
   ser[b_, i_, j_, kk_] := ser[b, i, j, kk] = With[{en = Bw[[b, 2, i, j]]}, Block[{$MinPrecision = wp + 40, $MaxPrecision = wp + 40},
       Module[{ev, nv, dv, c = {}},
        ev[p_] := With[{v = N[p /. xv -> xsH, wp + 40]}, If[ListQ[v], v, ConstantArray[v, m]]];
        nv = ev /@ PadRight[en["n"], kk + 1]; dv = ev /@ PadRight[en["d"], kk + 1];
        Do[AppendTo[c, (nv[[k + 1]] - Sum[dv[[q + 1]] c[[k - q + 1]], {q, 1, k}])/dv[[1]]], {k, 0, kk}];
        c]]];
   vB[i_, j_, r_] := Module[{tot = None},
     Do[With[{en = Bw[[b, 2, i, j]]}, If[en =!= <||> && r >= en["lo"],
        With[{v = Bw[[b, 1]] ser[b, i, j, mmax + a[[i]] - a[[j]] - en["lo"]][[r - en["lo"] + 1]]}, tot = If[tot === None, v, tot + v]]]], {b, Length[Bw]}];
     If[tot === None, None, SetPrecision[tot, wp]]];
   (* rescaled matrices B'_mm = [eps^(mm + a_i - a_j)] B_ij, times dlam *)
   A = Association[Table[mm -> Association[Flatten[Table[With[{v = vB[i, j, mm + a[[i]] - a[[j]]]}, If[v === None, Nothing, {i, j} -> v dx]], {i, nS}, {j, nS}]]], {mm, 0, mmax}]];
   (* x517f: ser keeps its values in a definition that refers to ser itself; such a Module symbol is not removed when leg returns,
      so the node series of every piece stayed in memory: 1.3 GB per piece in F13, 84 pieces at the point 59/20, -17/25, 19/20,
      110 GB.  The series are not needed once A is built. *)
   Clear[ser];
   gr = Graph[Range[nS], Select[DirectedEdge[#[[2]], #[[1]]] & /@ Keys[A[0]], #[[1]] =!= #[[2]] &]];
   units = ConnectedComponents[gr]; bOf = Association[Flatten[Table[Thread[units[[u]] -> u], {u, Length[units]}]]];
   ord = TopologicalSort[Graph[Range[Length[units]], Union[(DirectedEdge[bOf[#[[2]]], bOf[#[[1]]]] &) /@ Select[Keys[A[0]], bOf[#[[1]]] =!= bOf[#[[2]]] &]]]];
   (* the block matrix 1 - Q diag(x' B'_0) does not depend on the eps order: factor once per unit *)
   (* x469i: the linear algebra at fixed precision wp.  With significance arithmetic the LU factorization of the large coupled blocks
      (P3, F69, F149) loses all tracked digits (pivots 0., Divide::indet, overflow) although the matrices are regular on the path;
      the point transport avoided this with 240 digits.  The accuracy is then measured by the node-number difference. *)
   Block[{$MinPrecision = wp, $MaxPrecision = wp},
   lsf = Association[Table[u -> With[{b = units[[u]], nb = Length[units[[u]]]}, LinearSolve[N[ArrayFlatten[Table[If[i == j, IdentityMatrix[m], 0] -
          If[KeyExistsQ[A[0], {b[[i]], b[[j]]}], ch["Q"] . DiagonalMatrix[A[0][{b[[i]], b[[j]]}]], 0], {i, nb}, {j, nb}]], wp]]], {u, Length[units]}]];
   G = <||>;
   Do[Module[{F = Association[Table[i -> ConstantArray[0, m], {i, nS}]]},
      Do[KeyValueMap[Function[{ij, v}, If[k - mm >= Kmin, F[ij[[1]]] += v G[{ij[[2]], k - mm}]]], A[mm]], {mm, 1, Min[mmax, k - Kmin]}];
      Do[With[{b = units[[u]]}, Module[{nb = Length[b], r, sol},
         rhs = Flatten[Table[ConstantArray[g0[[i, k - Kmin + 1]], m] + ch["Q"] . (F[i] + Total[Join[{ConstantArray[0, m]},
               Table[If[! MemberQ[b, j] && KeyExistsQ[A[0], {i, j}], A[0][{i, j}] G[{j, k}], Nothing], {j, nS}]]]), {i, b}]];
         sol = lsf[u][rhs];
         Do[G[{b[[p]], k}] = sol[[(p - 1) m + Range[m]]], {p, nb}];
         (* end value: g(1) = g(0) + wE . integrand *)
         Do[With[{i = b[[p]]}, res[[i, k - Kmin + 1]] = g0[[i, k - Kmin + 1]] + ch["wE"] . (F[i] + Total[Join[{ConstantArray[0, m]},
                Table[If[KeyExistsQ[A[0], {i, j}], A[0][{i, j}] G[{j, k}], Nothing], {j, nS}]]])], {p, nb}]]], {u, ord}]], {k, Kmin, Kmax}]];
   If[dumpQ, AppendTo[nodeDump, <|"x0" -> x0, "x1" -> x1, "m" -> m, "tau" -> tau, "wE" -> ch["wE"],
      "G" -> Association[Flatten[Table[With[{o = k + a[[i]]}, If[hlo <= o, {S[[i]], o} -> G[{i, k}], Nothing]], {i, nS}, {k, Kmin, Kmax}]]]|>]];
   res];
(* boundary at (3, -1/2): g_i order k = h_i order k + a_i *)
gB[f_] := Table[With[{o = k + a[[i]]}, If[hlo <= o <= hB, SetPrecision[f[[i, o - hl0 + 1]], wp], 0]], {i, nS}, {k, Kmin, Kmax}];
run[m_, gb_, pcs_] := Fold[Function[{g, pc}, leg[lam, pc[[1]], pc[[2]], g, m]], gb, pcs];
(* x517e: the three transports are independent of each other.  env X517_PART = 1 | 2 | 3: this process does one of them and writes it
   (three processes side by side, x517e_arr.sh); X517_PART = join: the three files are read; unset: one after the other as before.
   (Subkernels were tried in x517d: the same transport ran more than ten times slower there, cause not found.) *)
part = Environment["X517_PART"] /. $Failed -> "0";
pf[k_] := odir <> "Kfam/" <> fam <> "_ev517_" <> pT <> If[btag === "", "", "." <> btag] <> ".part" <> ToString[k] <> If[cmpSide == 1, "u", "d"] <> ".m";
If[MemberQ[{"A1", "A2", "R"}, part], Module[{mN = If[part === "A1", nn, Round[3 nn/4]], rA, nf},
   nf = odir <> "Kfam/" <> fam <> "_nodes517_" <> pT <> If[btag === "", "", "." <> btag] <> "." <> part <> ".wxf";
   dumpQ = True; nodeDump = {}; rA = run[mN, Im[gB[If[part === "R", fP, fT]]], piecesU];
   If[! MatrixQ[rA] || Length[nodeDump] =!= Length[piecesU], Print["FAIL: the transport did not return its table or its nodes"]; Exit[5]];
   Export[nf <> ".tmp", <|"fam" -> fam, "point" -> {s1, t1, y1}, "mode" -> part, "boundary" -> FileNameTake[trn], "nodes" -> mN, "digits" -> wp, "S" -> S, "hlo" -> hlo,
      "exactI" -> Association[Thread[S -> exI]], "realZeros" -> N[zN, 12], "pieces" -> nodeDump,
      "end" -> Association[Flatten[Table[With[{o = k + a[[i]]}, If[hlo <= o, {S[[i]], o} -> rA[[i, k - Kmin + 1]], Nothing]], {i, nS}, {k, Kmin, Kmax}]]]|>, "WXF"];
   If[FileExistsQ[nf], DeleteFile[nf]]; RenameFile[nf <> ".tmp", nf];
   stamp["transport of the imaginary part of the ", If[part === "R", "response ", ""], "boundary at ", mN, " nodes, values at the nodes of ", Length[nodeDump], " pieces written"]; Exit[0]]];
Which[
 part === "1", Put[run[nn, gB[fT], piecesU], pf[1]]; stamp["transport at ", nn, " nodes"]; Exit[0],
 part === "2", Put[run[Round[3 nn/4], gB[fT], piecesD], pf[2]]; stamp["transport at ", Round[3 nn/4], " nodes", If[zN === {} || cmpSide == 1, "", ", other side of the real zeros"]]; Exit[0],
 part === "3", Put[run[Round[3 nn/4], gB[fP], piecesU], pf[3]]; stamp["response transport"]; Exit[0],
 part === "join", If[! AllTrue[pf /@ {1, 2, 3}, FileExistsQ], Print["FAIL: a transport file is missing"]; Exit[5]]; {r1, r2, rp} = Get /@ pf /@ {1, 2, 3}; DeleteFile /@ pf /@ {1, 2, 3};
   stamp["three transports read: ", nn, " nodes, ", Round[3 nn/4], " nodes", If[zN === {} || cmpSide == 1, "", " on the other side of the real zeros"], ", response"],
 True, r1 = run[nn, gB[fT], piecesU]; stamp["transport at ", nn, " nodes"];
   r2 = run[Round[3 nn/4], gB[fT], piecesD]; stamp["transport at ", Round[3 nn/4], " nodes", If[zN === {} || cmpSide == 1, "", ", other side of the real zeros"]];
   rp = run[Round[3 nn/4], gB[fP], piecesU]; stamp["response transport"]];
If[! (MatrixQ[r1] && Dimensions[r1] === Dimensions[r2] === Dimensions[rp]), Print["FAIL: a transport did not return its table"]; Exit[5]];
err = Max[Abs[Flatten[r1 - r2]]];
hOut = Association[Flatten[Table[With[{o = k + a[[i]]}, If[hlo <= o, {S[[i]], o} -> r1[[i, k - Kmin + 1]], Nothing]], {i, nS}, {k, Kmin, Kmax}]]];
hpOut = Association[Flatten[Table[With[{o = k + a[[i]]}, If[hlo <= o && rp[[i, k - Kmin + 1]] != 0, {S[[i]], o} -> rp[[i, k - Kmin + 1]], Nothing]], {i, nS}, {k, Kmin, Kmax}]]];
Put[<|"fam" -> fam, "s" -> s1, "t" -> t1, "s23" -> y1, "boundary" -> FileNameTake[trn], "S" -> S, "hlo" -> hlo, "exactTo" -> Min[exI], "exactI" -> Association[Thread[S -> exI]], "exactB" -> True, "path" -> "segment", "pieces" -> Length[piecesU], "realZeros" -> N[zN, 12], "cmpSide" -> cmpSide, "nodes" -> nn, "digits" -> wp, "E" -> eE, "htop" -> htop, "err" -> err, "h" -> hOut, "hp" -> hpOut|>,
  odir <> "Kfam/" <> fam <> "_ev517_" <> pT <> If[btag === "", "", "." <> btag] <> ".m"];
stamp["done; node-number", If[zN === {} || cmpSide == 1, "", " and side"], " difference ", ScientificForm[err, 3]];
