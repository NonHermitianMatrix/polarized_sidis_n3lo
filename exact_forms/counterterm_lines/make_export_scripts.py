# make_export_scripts.py: makes the export script of every set of spin states from export_line_integrand.wls
"""make_export_scripts.py (2026-12-31): export scripts for the counterterm lines of every set = export_line_integrand.wls (no integration) with the block from
'nxz = ' to 'Kall = ' (powers of v, kernels, sign, coefficient file) taken from the set's own production line script; the kernel r, A,
the colour type and the power of v are written out."""
import os; os.makedirs("x530", exist_ok=True)
def block(s):
    i = min(s.index(x) for x in ('nxz = <|', 'Get[odir <> "azimuthal_sets.m"]') if x in s); j = s.index('\n', s.index('Kall = '))+1
    return i, j
base = open('export_line_integrand.wls').read()
a = """",'proj':'", prj, "','K':{"];"""; assert base.count(a) == 1
base = base.replace(a, """",'proj':'", prj, "','wexp':", ToString[If[ln === "in", nxz[prj][[1]] - 1, nxz[prj][[2]] - 2]],
  ",'sun':", If[sunK, "1", "0"], ",'cf2':", If[kcol === 1, "0", "1"], ",'A':", is[If[sunK, Together[kA/kCA], kA]], ",'reg':", rat[If[sunK, Together[kr[vv]/kCA], kr[vv]]], ",'K':{"];""")
chk = """sunK = MemberQ[{"g<-g", "gL<-gL"}, kern];
If[! (kcol === 1 || Together[kcol - 2 kCF] === 0) || Together[kB - Which[sunK, kb0, kern === "u<-u", 3/2, True, 0]] =!= 0, Print["FAIL: kernel form"]; Exit[1]];
"""
bi, bj = block(base)
for n, f in {'qo': 'y182', 'HHqo': 'y188', 'xx': 'y09b', 'xb': 'y10b', 'L': 'y23', 'HH': 'y37', 'z': 'z'}.items():
    s = open(f+'_ctline.wls').read(); i, j = block(s)
    if n in ('L', 'HH'): print(s[i:j][:120], '...', s[i:j][-160:])
    # the remaining code before the masters must be the same as in x529
    k = 'ords = Range[-3, 1]'; m = 'Print["groups: "'
    d1, d2 = s[s.index(k):s.index(m)], base[base.index(k):base.index(m)]; print(n, 'common part identical:', d1 == d2)
    open('x530/x530_%s.wls' % n, 'w').write('(* x530_%s = x529_dump with the kernel block of %s_ctline; made by make_export_scripts.py *)\n' % (n, f)+base[:bi]+s[i:j]+chk+base[bj:])
