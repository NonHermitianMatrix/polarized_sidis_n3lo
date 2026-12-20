(* bubble_words_fix.m (2026-12-08, notes item 197): the bubble words and endpoint jets of x126 used b2cL[c]^k/k! with k = 0; for a mass equal to 1
   (b2cL[1] = 0) Mathematica gives 0^0 = Indeterminate, the log t of the box U then does not cancel and x126 exits ("log t left in box U").
   Same left-hand sides as x126: these definitions replace the old ones.  Load after region_two_mass_hard_box.m. *)
b2pf[a_, k_] := If[k == 0, 1, a^k/k!];
b2BW[{"c", c_}, k_] := <|{} -> b2pf[b2cL[c], k]|>;
b2BW[{"lin", E_}, k_] := b2BW[{"lin", E}, k] = gclean[Merge[Join[{<||>}, Table[b2pf[b2cL[E /. x -> 0], i] # & /@ expLb[b2linL[E], k - i], {i, 0, k}]], Total]];
jet[{"c", c_}, w_, k_] := If[MemberQ[{"T0", "A0"}, w], b2pf[b2cL[c], k], 0];
jet[{"lin", E_}, w_, k_] := With[{e0 = E /. x -> 0, e1 = E /. x -> 1, t1 = Coefficient[E, x]}, Switch[w, "T0", b2pf[b2cL[e0], k],
    "T1", If[k == 0, 0, -(t1/(7 e0)) b2pf[b2cL[e0], k - 1]], "A0", b2pf[b2cL[e1], k], "A1", If[k == 0, 0, -(4 t1/e1) b2pf[b2cL[e1], k - 1]], _, 0]];
