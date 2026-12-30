(* y37_cmp (2026-12-23, notes 245(i), class 3): the mirror-reduced raw set HM against the full raw helicity set at one loop, at the point:
   Kraw_HMc_pt.m (keys gq_HM, qg_HM) and Kraw_HH4_pt.m (keys gq_HH, qg_HH) of y37_K1pt must agree master by master, exactly in eps. *)
odir = Environment["CTDIR"];
a = Get[odir <> "Kraw_HMc_pt.m"]["K"]; b = Get[odir <> "Kraw_HH4_pt.m"]["K"];
Do[Module[{ka = a[ch <> "_HM"][lab], kb = b[ch <> "_HH"][lab], ks, bad},
   ks = Union[Keys[ka], Keys[kb]];
   bad = Select[ks, Together[Lookup[ka, Key[#], 0] - Lookup[kb, Key[#], 0]] =!= 0 &];
   Print[ch, " ", lab, ": masters ", Length[ks], ", differing ", Length[bad], If[bad === {}, "  PASS", "  FAIL"]];
   If[bad =!= {}, Print["   first differing master ", InputForm[First[bad]], ": HM/HH = ", InputForm[Factor[Together[Lookup[ka, Key[First[bad]], 0]/Lookup[kb, Key[First[bad]], 1]]]]]]],
  {ch, {"gq", "qg"}}, {lab, {"G", "PP"}}];
