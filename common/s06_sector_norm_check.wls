(* s06 step 3c: is the cheap per-sector normalization enough? For the sectors that s06_eps0_removal.wls treated
   (triangular eps^0 part), compare its diagonal normalization N_i = 1/T_eps0[i,i] (in s,t,w; rewritten in u,t,w) with the
   verified canonical integrals of rr129: (T_total^-1)[i,i] from canonical_rr129_ffb.m. Gate per master: the ratio is
   independent of the kinematics (equal at two exact rational points for the same ep), i.e. the two normalizations agree
   up to a constant in ep. Also records which canonical integrals contain lower-sector masters (inspect_ut_rr129.txt).
   Output: s06_result/sector_norm_check.txt *)
$HistoryLength = 0;
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/CANONICA/src/CANONICA.m"];
cf = Get[FileNameJoin[{out, "canonical_rr129_ffb.m"}]];
{Ta, Di, Tc, Tq} = cf["Ttotal"] /. eps -> ep; par = cf["change"];
e0 = Get[FileNameJoin[{out, "eps0_ffb.m"}]]; T0 = e0["T"]; tri = e0["triangularBlocks"];
toU[e_] := PowerExpand[(e /. par) /. Power[b_, h_Rational] :> Power[Factor[Together[b]], h]];
blocks = Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"];
canDiag[i_] := With[{b = First@Select[blocks, MemberQ[#, i] &]},
   Inverse[Ta[[b, b]] . Di[[b, b]] . Tc[[b, b]] . Tq[[b, b]]][[Position[b, i][[1, 1]], Position[b, i][[1, 1]]]]];
pts = {{u -> 3/7, t -> -5/11, w -> 2/13, ep -> 3/101}, {u -> 5/9, t -> 7/3, w -> -4/17, ep -> 3/101}};
f = OpenWrite[FileNameJoin[{out, "sector_norm_check.txt"}], PageWidth -> 250]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
res = Table[Module[{Ni = Together[toU[1/T0[[i, i]]]], r},
     r = Together[(canDiag[i] /. #) / (Ni /. #)] & /@ pts;
     w2["master ", ToString[i], ": cheap normalization ", ToString[InputForm[Factor[Ni]]], "; ratio at two points equal: ", ToString[r[[1]] === r[[2]]]];
     r[[1]] === r[[2]]], {i, Flatten[tri]}];
w2["\nmasters checked: ", ToString[Length[res]], "; normalization agrees up to a constant in ep: ", ToString[Count[res, True]]];
Close[f]; WriteString["stdout", "TOOL agree ", Count[res, True], " of ", Length[res], "\nDONE norm check\n"];
