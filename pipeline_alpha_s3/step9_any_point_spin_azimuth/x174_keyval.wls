(* x174_keyval.wls (2026-12-12, notes items 216(f), 218): region integrals by type key, without a frame.
   usage: x174_keyval.wls <tag> <K> <fam> <i1,..,i9> [<fam> <i1,..,i9> ...]  ->  keyval/<tag>.m
   For every master: regionSpecs[lines, idx] (classes -1 and -2 of the collinear kind; the library of the row driver x166f, loaded in the
   same order) and specRhs[sp, lam, k, 1, K]: the eps-series of R_m = sin(pi a) K_m/(sin(2 pi eps) K_sun), a = k + lam eps, in units of the
   cut sunrise, exact (G1[w] = G(w; 1)).  With spv = 1 the value does not depend on a frame: a row of the driver is this value times
   |spv|^(lam eps) spv^k (x110q specRhs).  Eikonal and kite specs come from their own tables and are not evaluated here. *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; tag = args[[1]]; K = ToExpression[args[[2]]];
jobs = Partition[Drop[args, 2], 2]; fam = jobs[[1, 1]];
Get[odir <> "gpl_intc.m"]; Get[odir <> "x109b_regionLP.m"]; Get[odir <> "gpl2.m"]; Get[odir <> "gpl3c.m"]; Get[odir <> "x110q_regspec.m"]; Get[odir <> "x124_tri3.m"]; Get[odir <> "x126_box2mh.m"]; Get[odir <> "b2can.m"]; Get[odir <> "x146_hbox.m"]; Get[odir <> "x148_ombox.m"]; Get[odir <> "x165b_rayspec.m"]; Get[odir <> "x165_pairspec10.m"]; Get[odir <> "x134_nestnum.m"]; Get[odir <> "x141_nestdot.m"]; Get[odir <> "x139_box2me.m"]; Get[odir <> "x111_box1b.m"]; okPairs = pairFile[fam, odir <> "allch_e/pairs_S.txt"]; {okTrips, okKites} = tripFile[fam, odir <> "allch_e/trips_g.txt"]; Get[odir <> "x111_factspec.m"]; DownValues[specRhsF] = DownValues[specRhs] /. specRhs -> specRhsF; Clear[specRhs];
Get[odir <> "x112_kite.m"]; Get[odir <> "x150_kite.m"]; Get[odir <> "x163_b2fix.m"]; Get[odir <> "x167b_b2fast.m"]; Get[odir <> "x164b_kitegen.m"];   (* x163: 0^0 in the x126 bubble words and jets *)   (* x110ze: F42 m43 kite region (notes item 176) *)
specRhs[sp_, lam_, k_, spv_, K_] := If[KeyExistsQ[sp, "kiteS"], kiteRhsG[lam, k, spv, K, sp["ksgn"], sp["kiteS"]], If[KeyExistsQ[sp, "kite"], kiteRhs[lam, k, spv, K, Lookup[sp, "kfac", -4]], If[KeyExistsQ[sp, "twinRhs"], With[{r = Expand[sp["twinRhs"]]}, Total[Table[eps^o Coefficient[r, eps, o], {o, Exponent[r, eps, Min], K}]]],
   specRhsF[sp, lam, k, spv, K]]]]; Get[odir <> "x111_eikspec2.m"]; Get[odir <> "x166_eikspec3.m"]; Get[odir <> "x127_eikin.m"]; Get[odir <> "x128_nest2.m"]; tfTwo = MemberQ[args, "tf2"]; DownValues[specRhsSlow] = DownValues[specRhsF] /. specRhsF -> specRhsSlow; If[! MemberQ[args, "slowrhs"], Get[odir <> "x158_fastrhs.m"];
  (* x166c: x158 replaced specRhsF as a whole and so dropped the "2fe" (x111_box1b) and "prod" (x111_factspec) wrappers; its fast function
     is the BASE of that chain (same term types as x110q's specRhs): install it as specRhsB0 and rebuild specRhsF from the saved chain *)
  DownValues[specRhsB0] = DownValues[specRhsF] /. specRhsF -> specRhsB0; DownValues[specRhsF] = DownValues[specRhsSlow] /. specRhsSlow -> specRhsF];   (* x158: order-by-order assembly of the rhs series *)
res = {};
Do[Module[{f = jb[[1]], idx = ToExpression["{" <> jb[[2]] <> "}"], fl, sps, out},
   fam = f; fl = Get[odir <> "allch_e/families.m"][f];
   okPairs = pairFile[f, odir <> "allch_e/pairs_S.txt"]; {okTrips, okKites} = tripFile[f, odir <> "allch_e/trips_g.txt"];
   sps = Quiet[regionSpecs[fl, idx]];
   stamp[f, " ", InputForm[idx], ": specs ", InputForm[{#["cls"], #["aexp"], Length[#["terms"]]} & /@ sps], "; refusals ", InputForm[Union[whyNone]]];
   out = Table[Module[{lam = Switch[sp["cls"], "-1", -1, "-3", -3, "-4", -4, _, -2], k, tt},
      k = Round[(sp["aexp"] - lam eps) /. eps -> 0];
      tt = AbsoluteTiming[Check[specRhs[sp, lam, k, 1, K], $Failed]];
      stamp["   class ", sp["cls"], " k = ", k, ": ", Round[tt[[1]]], " s, lowest order ", If[tt[[2]] === $Failed || tt[[2]] === 0, "-", Exponent[tt[[2]], eps, Min]],
       ", leaves ", LeafCount[tt[[2]]]];
      <|"cls" -> sp["cls"], "lam" -> lam, "k" -> k, "aexp" -> sp["aexp"], "nterms" -> Length[sp["terms"]], "time" -> tt[[1]], "value" -> tt[[2]]|>], {sp, sps}];
   AppendTo[res, <|"fam" -> f, "idx" -> idx, "K" -> K, "refusals" -> Union[whyNone], "specs" -> out|>];
   Put[res, odir <> "keyval/" <> tag <> ".m"]], {jb, jobs}];
stamp["done: ", Length[res], " masters"];
