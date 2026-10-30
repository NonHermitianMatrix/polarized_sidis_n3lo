(* s06 step 2o: independent end-to-end check of the canonical form of family FAMILY (d-factorizing basis), and its outputs.
   Chain (convention M = T M', A' = T^-1 (A T - dT)):
     s06_assemble.wls   T_asm (s,t,w)            assemble_ffb.m "T"
     s06_offdiag2.wls   D^-1 with D = diag(ep^k)  (A1 = D A D^-1), then Tconst (A2 = Tc^-1 A1 Tc),
                        change of variables s -> s(u,t,w) with sqrt(P) = u (masters unchanged), then CANONICA "trafo".
   T_total(u,t,w,ep) = T_asm . D^-1 . Tconst . trafo.
   Gates (exact, at rational points, R38): (1) T_total^-1 (A_u T_total - d T_total) equals the CANONICA result A_can,
   where A_u is the ORIGINAL Kira-basis matrix (de_matrix_ffb.m) rewritten in (u,t,w) by the chain rule;
   (2) A_can = ep S with S ep-independent; (3) integrability of A_can. Outputs: canonical_rr129_ffb.m (S, letters, T_total). *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[nm_, t_] := (gates[nm] = TrueQ[t]; pr["GATE ", nm, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];   (* famName, out, ... *)
tStart = AbsoluteTime[]; tm[label_] := pr["TIME ", label, " ", Round[AbsoluteTime[] - tStart, 0.1], " s"];   (* phase timings *)
vars = {s, t, w};
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/CANONICA/src/CANONICA.m"];   (* before reading results that contain eps *)
od = Get[FileNameJoin[{out, "offdiag.m"}]];
gate["input_offdiag_passed", TrueQ[And @@ Values[od["gates"]]]];
If[!gates["input_offdiag_passed"], pr["ALLCHECKS FAIL"]; Exit[]];
Acan = od["A"] /. eps -> ep; trafo = od["trafo"] /. eps -> ep; kvec = od["k"]; Tc = od["Tconst"]; par = od["change"]; yv = od["variables"];
Tasm = Get[FileNameJoin[{out, "assemble.m"}]]["T"];
A0 = Get[FileNameJoin[{out, "de_matrix.m"}]]["A"]; n = Length[A0[[1]]];
gate["shapes", Dimensions[Acan] === {3, n, n} && Dimensions[trafo] === {n, n} && Dimensions[Tasm] === {n, n} && Length[kvec] === n && Dimensions[Tc] === {n, n}];
gate["no_complex_rescaling", od["complexRescaled"] === {}];   (* the chain below has no i-rescaling step *)
toU[e_] := PowerExpand[(e /. par) /. Power[b_, h_Rational] :> Power[Factor[Together[b]], h]];
TasmU = Map[Together, toU[Tasm], {2}];
gate["T_asm_rational_in_u", FreeQ[TasmU, Power[_, _Rational]]];
Dinv = DiagonalMatrix[ep^(-kvec)];
dTasmU = Table[Map[Together, D[TasmU, yv[[j]]], {2}], {j, 3}]; dTrafo = Table[D[trafo, yv[[j]]], {j, 3}];
Au = Table[Sum[toU[A0[[i]]] D[vars[[i]] /. par, yv[[j]]], {i, 3}], {j, 3}];
pts = {Append[Thread[yv -> {3/7, -5/11, 2/13}], ep -> 3/101], Append[Thread[yv -> {5/9, 7/3, -4/17}], ep -> -2/97]};
(* T_total = TasmU . Dinv . Tc . trafo and its derivative by the product rule (Dinv, Tc constant), all at the point *)
check[pt_] := Module[{Ta = TasmU /. pt, M = (Dinv . Tc) /. pt, Trp = trafo /. pt, T, Ti, ok = True},
   T = Ta . M . Trp; Ti = Inverse[T];
   Do[With[{dT = (dTasmU[[j]] /. pt) . M . Trp + Ta . M . (dTrafo[[j]] /. pt)},
       ok = ok && Together[Ti . ((Au[[j]] /. pt) . T - dT) - (Acan[[j]] /. pt)] === ConstantArray[0, {n, n}]], {j, 3}]; ok];
gate["end_to_end_transformation", AllTrue[pts, check]];
gate["vanishes_at_ep0", AllTrue[Flatten[Acan /. ep -> 0], # === 0 &]];
Sm = Map[Together, Acan/ep, {3}];
gate["S_ep_independent", FreeQ[Sm, ep]];
gate["integrability", And @@ Flatten@Table[With[{pt = pts[[1]]}, Together[(D[Acan[[a]], yv[[b]]] /. pt) - (D[Acan[[b]], yv[[a]]] /. pt) + (Acan[[a]] /. pt) . (Acan[[b]] /. pt) - (Acan[[b]] /. pt) . (Acan[[a]] /. pt)] === ConstantArray[0, {n, n}]], {a, 3}, {b, a + 1, 3}]];
letters = Select[DeleteDuplicates@Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[Sm]], !FreeQ[#, Alternatives @@ yv] &];
pr["TOOL letters of the canonical form in ", yv, ": ", Length[letters], " ", InputForm[letters]];
If[And @@ Values[gates],
  Put[<|"family" -> famName, "variables" -> yv, "change" -> par, "S" -> Sm, "letters" -> letters, "Ttotal" -> {TasmU, Dinv, Tc, trafo},
     "note" -> "Ttotal = TasmU.Dinv.Tc.trafo; g = Ttotal^-1 M (M = Kira d-factorizing masters, preferred_basis.txt); dg = ep (S_u du + S_t dt + S_w dw) g", "gates" -> gates|>,
    FileNameJoin[{out, "canonical.m"}]]];
tm["total"]; pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE verify canonical"];
