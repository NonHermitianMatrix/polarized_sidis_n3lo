(* x188_hjnum.wls (2026-12-13, notes item 226): numerical values of all transport coefficients that the compact store keyval/vc uses.
   usage: x188_hjnum.wls <i> <n> [holo file]   (definitions number i mod n of keyval/hj/*.def.m; output keyval/hj/<hid>.num.m:
   Association {s, component, order} -> value, 20 digits; poles and orders = the union over the store, extra poles are added on rerun). *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; ci = ToExpression[args[[1]]]; cn = ToExpression[args[[2]]];
fam = "F29"; K = 3;
Get[odir <> "gpl_intc.m"]; Get[odir <> "x109b_regionLP.m"]; Get[odir <> "gpl2.m"]; Get[odir <> "gpl3c.m"]; Get[odir <> "x110q_regspec.m"]; Get[odir <> "x124_tri3.m"]; Get[odir <> "x126_box2mh.m"]; Get[odir <> "b2can.m"]; Get[odir <> "x146_hbox.m"]; Get[odir <> "x148_ombox.m"]; Get[odir <> "x165b_rayspec.m"]; Get[odir <> "x165_pairspec10.m"]; Get[odir <> "x134_nestnum.m"]; Get[odir <> "x141_nestdot.m"]; Get[odir <> "x139_box2me.m"]; Get[odir <> "x111_box1b.m"]; okPairs = pairFile[fam, odir <> "allch_e/pairs_S.txt"]; {okTrips, okKites} = tripFile[fam, odir <> "allch_e/trips_g.txt"]; Get[odir <> "x111_factspec.m"]; DownValues[specRhsF] = DownValues[specRhs] /. specRhs -> specRhsF; Clear[specRhs];
Get[odir <> "x112_kite.m"]; Get[odir <> "x150_kite.m"]; Get[odir <> "x163_b2fix.m"]; Get[odir <> "x167b_b2fast.m"]; Get[odir <> "x164b_kitegen.m"];   (* x163: 0^0 in the x126 bubble words and jets *)   (* x110ze: F42 m43 kite region (notes item 176) *)
specRhs[sp_, lam_, k_, spv_, K_] := If[KeyExistsQ[sp, "kiteS"], kiteRhsG[lam, k, spv, K, sp["ksgn"], sp["kiteS"]], If[KeyExistsQ[sp, "kite"], kiteRhs[lam, k, spv, K, Lookup[sp, "kfac", -4]], If[KeyExistsQ[sp, "twinRhs"], With[{r = Expand[sp["twinRhs"]]}, Total[Table[eps^o Coefficient[r, eps, o], {o, Exponent[r, eps, Min], K}]]],
   specRhsF[sp, lam, k, spv, K]]]]; Get[odir <> "x111_eikspec2.m"]; Get[odir <> "x166_eikspec3.m"]; Get[odir <> "x127_eikin.m"]; Get[odir <> "x128_nest2.m"]; tfTwo = MemberQ[args, "tf2"]; DownValues[specRhsSlow] = DownValues[specRhsF] /. specRhsF -> specRhsSlow; If[! MemberQ[args, "slowrhs"], Get[odir <> "x158_fastrhs.m"];
  (* x166c: x158 replaced specRhsF as a whole and so dropped the "2fe" (x111_box1b) and "prod" (x111_factspec) wrappers; its fast function
     is the BASE of that chain (same term types as x110q's specRhs): install it as specRhsB0 and rebuild specRhsF from the saved chain *)
  DownValues[specRhsB0] = DownValues[specRhsF] /. specRhsF -> specRhsB0; DownValues[specRhsF] = DownValues[specRhsSlow] /. specRhsSlow -> specRhsF];   (* x158: order-by-order assembly of the rhs series *)
Get[odir <> If[Length[args] >= 3, args[[3]], "x186b_holo.m"]]; Get[odir <> "x187c_hjnum.m"];
need = Union[Flatten[Table[Cases[Get[f]["value"], G1[{"HJ", h_, s_, q_, n_}] :> {h, s, n}, Infinity], {f, FileNames["*.m", odir <> "keyval/vc"]}], 1]];
byh = GroupBy[need, First]; hids = Sort[Keys[byh]];
stamp["store uses ", Length[need], " (transport, pole, order) triples of ", Length[hids], " transports"];
Do[Module[{h = hids[[i]], def, poles, kn, file, old, r, tt},
   file = odir <> "keyval/hj/" <> h <> ".num.m"; def = Get[odir <> "keyval/hj/" <> h <> ".def.m"];
   poles = Union[byh[h][[All, 2]]]; kn = Max[byh[h][[All, 3]]];
   old = If[FileExistsQ[file], Get[file], <||>];
   If[AllTrue[poles, KeyExistsQ[old, {#, 1, kn}] &], stamp[h, ": present"],
    tt = AbsoluteTiming[hjNum[def, poles, kn]]; r = tt[[2]];
    stamp[h, " ", InputForm[def["tag"]], " twist ", InputForm[{def["al"], def["be"], def["facs"]}], ": dim ", Length[First[Values[def["Nt"]]]], ", poles ", Length[poles], ", orders 0..", kn, ": ", Round[tt[[1]]], " s, max |value| ",
     N[Max[Abs[Values[r]]], 4], ", numeric ", AllTrue[Values[r], NumericQ]];
    If[AllTrue[Values[r], NumericQ], With[{tmp = file <> ".tmp" <> ToString[$ProcessID]}, Put[r, tmp]; Quiet[RenameFile[tmp, file, OverwriteTarget -> True]]]]]], {i, Select[Range[Length[hids]], Mod[#, cn] == Mod[ci, cn] &]}];
stamp["done ", ci, "/", cn];
