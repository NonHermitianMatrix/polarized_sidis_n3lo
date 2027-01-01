#!/usr/bin/env python3
# delta_term_gg.py: the delta(s23) term of gg
# delta_term_gg.py (2026-12-23, notes 245(i)): the delta(s23) coefficient of the gluon-gluon channel at O(alpha_s^3):
#   |one-loop gamma* g(p) -> g(k1) g(k2)|^2 (quark loop, colour d^abc, charge sum of all flavours), every Stokes pair.
# Source: arXiv:2306.10170, ancillary FiniteRemainders/Vggg/decay.m (one-loop vector helicity coefficients alpha_i (+++), gamma_i (+--),
#   decay region), Sec. 6 (helicity amplitudes, permutations, parity), continued as in two_loop_hard_function.py.
# Method: the eight helicity amplitudes M(l1,l2,l3; C) for a photon vector C, from spinor products (crossed momentum: both spinors
#   times i); a real polarization vector e of gluon i is expanded in eps_(i,+-) (reference p_(i+1), cyclic): e = c+ eps+ + c- eps-,
#   c+- = -e.eps-+, so the amplitude with real polarization vectors is sum c c c M; then the Stokes tensors of the reference.
# Normalization: the same prefactor as the q qbar g amplitude in the paper; calibrated by evaluating gamma* g -> q qbar with the
#   same spinor machinery and comparing with the trace result of two_loop_hard_function.py (which is fixed by the O(alpha_s^2) files).
# usage: python3 delta_term_gg.py <y04_out.pkl> <s> <t>         (Q = 1; no mu or B dependence at this order)
import re, os, sys
from mpmath import mp, mpf, mpc, pi, zeta, log, sqrt
import goncharov_polylogarithms as gpl
import two_loop_hard_function as h
from two_loop_hard_function import LP, NC, NF, NFG, mdot, vadd, vscale

DECAYG = os.path.join(h.PUB, "arxiv_2306.10170", "FiniteRemainders", "Vggg", "decay.m")
_GL = []; _GI = {}; _RU = None
def _load():
    global _RU
    if _RU is not None: return
    s = re.sub(r"\s+", " ", open(DECAYG).read().replace("\\\n", "")).strip()[1:-1]
    idx = [(m.start(), m.end(), m.group(1), int(m.group(2)), int(m.group(3))) for m in re.finditer(r"(alpha|beta|gamma|delta)\[(\d), (\d)\] -> ", s)]
    def gsub(m):
        parts = [x.strip() for x in m.group(1).split(",")]; key = (parts[-1], tuple(parts[:-1]))
        if key not in _GI: _GI[key] = len(_GL); _GL.append(key)
        return "g%d_" % _GI[key]
    _RU = {}
    for n, (a, b, nm, i, lp) in enumerate(idx):
        if nm not in ("alpha", "gamma") or lp != 1: continue
        e = s[b:(idx[n + 1][0] if n + 1 < len(idx) else len(s))].strip().rstrip(",").strip()
        e = re.sub(r"G\[([^\[\]]*)\]", gsub, e).replace("Zeta[3]", "zeta3")
        assert "[" not in e
        e = e.replace("^", "**"); e = re.sub(r"\*\*(\d+)", lambda m: "**@%s@" % m.group(1), e)
        e = re.sub(r"(?<![\w@.])(\d+)(?![\w@.])", r"R(\1)", e).replace("@", "")
        _RU[(nm, i)] = compile(e, "<ggg %s%d>" % (nm, i), "eval")

def coeffs(X, Y, Z, nodes=200):
    """one-loop alpha_i, gamma_i of V -> ggg as functions of (y, z) = (Y, Z) at q^2 = -1; continuation rule from the sign pattern."""
    _load(); ipi = mpc(0, pi)
    if Z < 0 and X > 0 and Y > 0:                  # the invariants of Y and X rotated
        lny = log(Y); lnz = log(-Z) - ipi; zs = {}
        if 0 < (-Y) / Z < 1: zs[-Y] = -1
        if 0 < (1 - Y) / Z < 1: zs[1 - Y] = +1
    elif X < 0 and Y > 0 and Z > 0:                # the invariants of Y and Z rotated
        lny = log(Y); lnz = log(Z); zs = {}
        if Z > 1: zs[mpf(1)] = -1
        if 0 < (1 - Y) / Z < 1: zs[1 - Y] = -1
    else: raise ValueError("region not implemented")
    ys = {mpf(1): -1} if Y > 1 else {}
    Ez = gpl.GPL(Z, lnz, sides=zs, n=nodes); Ey = gpl.GPL(Y, lny, sides=ys, n=nodes)
    let = {"0": 0, "1": mpf(1), "-y": -Y, "1 - y": 1 - Y}
    ns = {"R": mpf, "I": mpc(0, 1), "Pi": +pi, "zeta3": zeta(3), "y": Y, "z": Z, "q2": mpf(-1), "Nc": mpf(1), "Nf": mpf(1)}
    for k, (var, word) in enumerate(_GL):
        ns["g%d_" % k] = (Ez if var == "z" else Ey).G(tuple(let[w] for w in word))
    return {k: mpc(eval(c, {"__builtins__": {}}, ns)) for k, c in _RU.items()}

# ---------------- spinors ----------------
class Sp:
    def __init__(self, moms):
        self.p = moms; self.l = []; self.lt = []
        for p in moms:
            sg = 1 if p[0] > 0 else -1; P = [sg * x for x in p]; r = sqrt(P[0] + P[3])
            l = [mpc(r), mpc(P[1], P[2]) / r]; lt = [mpc(r), mpc(P[1], -P[2]) / r]
            if sg < 0: l = [mpc(0, 1) * v for v in l]; lt = [mpc(0, 1) * v for v in lt]
            self.l.append(l); self.lt.append(lt)
    def ang(self, i, j): return self.l[i][0] * self.l[j][1] - self.l[i][1] * self.l[j][0]
    def sq(self, i, j): return -(self.lt[i][0] * self.lt[j][1] - self.lt[i][1] * self.lt[j][0])
    def vec(self, a, b):
        """<a|gamma^mu|b]"""
        A = self.l[a]; B = self.lt[b]
        return [A[0] * B[0] + A[1] * B[1], A[0] * B[1] + A[1] * B[0], mpc(0, 1) * (A[0] * B[1] - A[1] * B[0]), A[0] * B[0] - A[1] * B[1]]
class Flip:
    """parity image: angle and square brackets exchanged."""
    def __init__(self, S): self.S = S; self.p = S.p
    def ang(self, i, j): return self.S.sq(j, i)
    def sq(self, i, j): return self.S.ang(j, i)
    def vec(self, a, b): return self.S.vec(b, a)

R2 = lambda: sqrt(mpf(2))
def Mppp(S, C, al):
    a, b, c = 0, 1, 2
    return (al[0] * mdot(S.p[a], C) + al[1] * mdot(S.p[b], C) - al[2] / 2 * S.ang(a, c) * S.sq(b, c) * mdot(S.vec(b, a), C)) / (R2() * S.ang(a, b) * S.ang(b, c) * S.ang(a, c))
def Mpmm(S, C, ga, perm):
    a, b, c = perm
    return S.ang(b, c) ** 3 / (R2() * S.ang(a, b) * S.ang(a, c)) * (ga[0] * mdot(S.p[a], C) + ga[1] * mdot(S.p[b], C) - ga[2] / 2 * S.ang(a, c) * S.sq(b, c) * mdot(S.vec(b, a), C))

def ggg_hel(P, C, co):
    """the eight helicity amplitudes {(l1,l2,l3): M} for momenta P = (p1,p2,p3), photon vector C; co = coefficient sets."""
    S = Sp(P); F = Flip(S)
    al = [co["yz"][("alpha", i)] for i in (1, 2, 3)]
    g = {k: [co[k][("gamma", i)] for i in (1, 2, 3)] for k in ("yz", "zy", "yx")}
    return {(1, 1, 1): Mppp(S, C, al), (-1, -1, -1): Mppp(F, C, al),
            (1, -1, -1): Mpmm(S, C, g["yz"], (0, 1, 2)), (-1, 1, 1): Mpmm(F, C, g["yz"], (0, 1, 2)),
            (-1, 1, -1): Mpmm(S, C, g["zy"], (1, 0, 2)), (1, -1, 1): Mpmm(F, C, g["zy"], (1, 0, 2)),
            (-1, -1, 1): Mpmm(S, C, g["yx"], (2, 1, 0)), (1, 1, -1): Mpmm(F, C, g["yx"], (2, 1, 0))}

def polcoef(S, i, ref, e):
    """e (real, e.p_i = 0) = c+ eps_(i,+) + c- eps_(i,-) + (multiple of p_i); eps with reference momentum index ref."""
    e = vadd(e, S.p[i], -mdot(e, S.p[ref]) / mdot(S.p[i], S.p[ref]))
    em = [v / (R2() * S.sq(i, ref)) for v in S.vec(i, ref)]          # eps_(i,-) = <i|gamma|ref]/(sqrt2 [i ref])
    ep = [v / (R2() * S.ang(ref, i)) for v in S.vec(ref, i)]         # eps_(i,+) = <ref|gamma|i]/(sqrt2 <ref i>)
    return {1: -mdot(e, em), -1: -mdot(e, ep)}

def hgg(s, t, nodes=200):
    """W[F][(j,i)] for gamma* g(p) -> g(k1) g(k2): labels 1 = k1, 2 = k2, 3 = -p;  (x, y, z) = (-s, -u, -t)."""
    s = mpf(s); t = mpf(t); u = -1 - s - t; f = h.frame(s, t)
    P = (f["k1"], f["k2"], vscale(f["p"], -1)); x, y, z = -s, -u, -t
    co = {"yz": coeffs(x, y, z, nodes), "zy": coeffs(x, z, y, nodes), "yx": coeffs(z, y, x, nodes)}
    S = Sp(P)
    out_axes = [f["eOutX"], f["eOutY"]]; in_axes = [f["eX"], f["eY"]]
    k2 = f["k2"]; n1 = vadd(f["eY"], k2, 0)
    v = vadd(f["p"], f["k1"], -mdot(f["p"], k2) / mdot(f["k1"], k2)); v = vadd(v, k2, -mdot(f["p"], f["k1"]) / mdot(f["k1"], k2))
    rec_axes = [n1, vscale(v, 1 / sqrt(-mdot(v, v)))]
    c1 = [polcoef(S, 0, 1, e) for e in out_axes]; c2 = [polcoef(S, 1, 2, e) for e in rec_axes]; c3 = [polcoef(S, 2, 0, e) for e in in_axes]
    phot = [(f["eL"], 1, f["Ep"] ** 2), (f["eX"], -1, 0), (f["eY"], -1, 0)]
    xh = 1 / (1 + s); W = {"F1": {}, "F2": {}}
    A = {}
    for m, (C, sg, wpp) in enumerate(phot):
        M = ggg_hel(P, C, co)
        for a in range(2):
            for n in range(2):
                for b in range(2):
                    A[(m, a, n, b)] = sum(c1[a][l1] * c2[n][l2] * c3[b][l3] * M[(l1, l2, l3)] for l1 in (1, -1) for l2 in (1, -1) for l3 in (1, -1))
    for j in range(4):
        for i in range(4):
            So = [[h._PST[j][b][a] for b in range(2)] for a in range(2)]; Si = [[h._PST[i][a][b] / 2 for b in range(2)] for a in range(2)]
            g = mpc(0); pp = mpc(0)
            for m, (C, sg, wpp) in enumerate(phot):
                tot = mpc(0)
                for a in range(2):
                    for b in range(2):
                        for a2 in range(2):
                            for b2 in range(2):
                                if So[a][b] == 0 or Si[a2][b2] == 0: continue
                                for n in range(2):
                                    tot += So[a][b] * Si[a2][b2] * A[(m, a, n, a2)] * A[(m, b, n, b2)].conjugate()
                g += sg * tot; pp += wpp * tot
            W["F1"][(j, i)] = -g / 2 + 2 * xh ** 2 * pp; W["F2"][(j, i)] = 12 * xh ** 3 * pp - xh * g
    return W

def gqq_spinor(s, t, Om, Ncv=3, Nfv=5):
    """gamma* g -> q(k1) qbar(k2) by the same spinor machinery: unpolarized and incoming-gluon-X entries at tree level and
    tree x one loop; labels 1 = k2 (antiquark), 2 = k1 (quark), 3 = -p (gluon, reference p2)."""
    s = mpf(s); t = mpf(t); f = h.frame(s, t)
    P = (f["k2"], f["k1"], vscale(f["p"], -1)); S = Sp(P); F = Flip(S)
    def val(nm, i, lp):
        v = Om[(nm, i, lp)]; return v.at(Ncv, Nfv) if isinstance(v, LP) else v
    def ML(S_, C, al):      # M_{L+}: <12>[13]^2 (a1 p3.C + a2 p2.C) - (a3/2) [13] <2|C|3]
        return (S_.ang(0, 1) * S_.sq(0, 2) ** 2 * (al[0] * mdot(S_.p[2], C) + al[1] * mdot(S_.p[1], C)) - al[2] / 2 * S_.sq(0, 2) * mdot(S_.vec(1, 2), C)) / R2()
    def MLm(S_, C, ga):     # M_{L-}: <23>^2 [12] (g1 p3.C + g2 p1.C) - (g3/2) <23> <3|C|1]
        return (S_.ang(1, 2) ** 2 * S_.sq(0, 1) * (ga[0] * mdot(S_.p[2], C) + ga[1] * mdot(S_.p[0], C)) - ga[2] / 2 * S_.ang(1, 2) * mdot(S_.vec(2, 0), C)) / R2()
    c3 = [polcoef(S, 2, 1, e) for e in (f["eX"], f["eY"])]
    phot = [(f["eL"], 1, f["Ep"] ** 2), (f["eX"], -1, 0), (f["eY"], -1, 0)]
    xh = 1 / (1 + s); res = {}
    for (l, m) in ((0, 0), (0, 1)):
        acc = {(F_, i): mpc(0) for F_ in ("F1", "F2") for i in (0, 1)}
        for (C, sg, wpp) in phot:
            amp = []
            for lp in (l, m):
                al = [val("alpha", i, lp) for i in (1, 2, 3)]; ga = [val("gamma", i, lp) for i in (1, 2, 3)]
                # quark helicity L: gluon +, -;  quark helicity R (parity images): gluon + from L-, gluon - from L+
                amp.append({("L", 1): ML(S, C, al), ("L", -1): MLm(S, C, ga), ("R", 1): MLm(F, C, ga), ("R", -1): ML(F, C, al)})
            for i in (0, 1):
                Si = [[h._PST[i][a][b] / 2 for b in range(2)] for a in range(2)]
                tot = mpc(0)
                for qh in ("L", "R"):
                    for a in range(2):
                        for b in range(2):
                            if Si[a][b] == 0: continue
                            Aa = sum(c3[a][lam] * amp[0][(qh, lam)] for lam in (1, -1)); Ab = sum(c3[b][lam] * amp[1][(qh, lam)] for lam in (1, -1))
                            tot += Si[a][b] * Aa * Ab.conjugate()
                acc[("F1", i)] += -sg * tot / 2 + 2 * xh ** 2 * wpp * tot; acc[("F2", i)] += 12 * xh ** 3 * wpp * tot - xh * sg * tot
        res[(l, m)] = acc
    return res

if __name__ == "__main__":
    mp.dps = int(os.environ.get("DPS", "30"))
    fr = lambda x: mpf(x.split("/")[0]) / mpf(x.split("/")[1]) if "/" in x else mpf(x)
    pkl = sys.argv[1]; s = fr(sys.argv[2]); t = fr(sys.argv[3])
    # calibration on gamma* g -> q qbar: spinor sums against the traces
    Wq, R, Om = h.hard("Hgq", s, t, 0)
    sp_ = gqq_spinor(s, t, Om)
    kap = None
    for F_ in ("F1", "F2"):
        for i in (0, 1):
            tr0 = Wq[F_][(0, i)][(0, 0)].at(3, 5); tr1 = Wq[F_][(0, i)][(0, 1)].at(3, 5)
            r0 = tr0 / sp_[(0, 0)][(F_, i)]; r1 = tr1 / sp_[(0, 1)][(F_, i)]
            if kap is None: kap = r0.real
            print("calibration Hgq %s {1,%d}: trace/spinor tree = %s   tree x one-loop = %s" % (F_, i + 1, mp.nstr(r0, 15), mp.nstr(r1, 15)))
    import delta_terms_qq_qg_gq as d6
    FS = d6.FileSide(pkl, s, t, 0, 0)
    H0 = FS.lp(FS.out[("Hgq", "F1", "{1, 1}")]["H0"]); ngq = H0 / Wq["F1"][(0, 0)][(0, 0)].c[(0, 0, 0)]
    W = hgg(s, t)
    # Delta3(Hgg) = N_gq * kappa * (c_g/c_q) * NFg^2 * a'^2 * W,  c_g/c_q = 2 (N^2-4)/N,  a' = alpha_s/(2 pi)
    col = ngq * kap * ((NC * NC - 4) / NC * 2) * NFG * NFG * (1 / (2 * pi)) ** 2
    for F_ in ("F1", "F2"):
        for pr in sorted(W[F_]):
            v = W[F_][pr]
            if abs(v) < mpf(10) ** (-mp.dps + 10): continue
            print("Hgg %s {%d, %d} Delta3 = %s   [W = %s]" % (F_, pr[0] + 1, pr[1] + 1, (col * v.real).clean(), mp.nstr(v, 15)))
