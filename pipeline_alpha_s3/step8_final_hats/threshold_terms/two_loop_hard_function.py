#!/usr/bin/env python3
# two_loop_hard_function.py: two-loop hard function of photon + quark -> quark + gluon and its crossings
# two_loop_hard_function.py (2026-12-23, notes 245(i)): the hard function of gamma* q -> q g and its crossings through two loops, for every spin pair
# of the reference format, at any (s, t) and any precision; colour (Nc, Nf, charge-weighted singlet) symbolic.
#
# Source: Gehrmann, Jakubcik, Mella, Syrrakos, Tancredi, arXiv:2306.10170, ancillary file FiniteRemainders/Vgqq/decay.m
#   (finite remainders of the helicity coefficients alpha_i, gamma_i of V -> qbar(p1) q(p2) g(p3), decay region, mu^2 = q^2,
#   IR subtraction with the pure-pole Z factor = MSbar hard matching coefficient; conventions of arXiv:2211.13596).
# Steps: (1) continuation to q^2 < 0 along s_ij -> |s_ij| e^(i theta) for the crossed invariants (all Im s_ij > 0);
#   on that path no letter crosses a straight integration segment; at the end letters land on the segments from definite sides
#   (function region() below); (2) form factors F_1..F_6 from alpha_i, gamma_i; (3) evolution from mu^2 = q^2 to a real mu^2
#   with the anomalous dimension of the three-parton amplitude; (4) Dirac traces with the spin insertions of the reference
#   (common/s02_define_spin_basis.wls, s03_born_spin_response.wls), Breit frame, Q = 1.
# Units: Q = 1.  Expansion parameter of the amplitude files: alpha_s/(2 pi).
import re, os, sys, threading
from mpmath import mp, mpf, mpc, pi, zeta, log, sqrt
import goncharov_polylogarithms as gpl

HERE = os.path.dirname(os.path.abspath(__file__))
PUB = os.environ.get("PUBLISHED_DIR", "/path/to/published")   # ancillary files of arXiv:2306.10170
DECAY = os.path.join(PUB, "arxiv_2306.10170", "FiniteRemainders", "Vgqq", "decay.m")

# ---------------- Laurent polynomials in (Nc, Nf, NFg) with complex coefficients ----------------
class LP:
    __slots__ = ("c",)
    def __init__(self, c=None): self.c = c or {}
    @staticmethod
    def num(v): return LP({(0, 0, 0): mpc(v)}) if v != 0 else LP()
    @staticmethod
    def mono(e): return LP({tuple(e): mpc(1)})
    def _co(self, o): return o if isinstance(o, LP) else LP.num(o)
    def __add__(self, o):
        o = self._co(o); r = dict(self.c)
        for k, v in o.c.items(): r[k] = r.get(k, 0) + v
        return LP(r)
    __radd__ = __add__
    def __neg__(self): return LP({k: -v for k, v in self.c.items()})
    def __sub__(self, o): return self + (-self._co(o))
    def __rsub__(self, o): return self._co(o) + (-self)
    def __mul__(self, o):
        if not isinstance(o, LP): return LP({k: v * o for k, v in self.c.items()})
        r = {}
        for k1, v1 in self.c.items():
            for k2, v2 in o.c.items():
                k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2]); r[k] = r.get(k, 0) + v1 * v2
        return LP(r)
    __rmul__ = __mul__
    def inv(self):
        assert len(self.c) == 1, "division by a non-monomial colour factor"
        (k, v), = self.c.items(); return LP({(-k[0], -k[1], -k[2]): 1 / v})
    def __truediv__(self, o): return self * (o.inv() if isinstance(o, LP) else 1 / mpc(o))
    def __rtruediv__(self, o): return self.inv() * o
    def __pow__(self, n):
        n = int(n)
        if n < 0: return self.inv() ** (-n)
        r = LP.num(1)
        for _ in range(n): r = r * self
        return r
    def conj(self): return LP({k: v.conjugate() for k, v in self.c.items()})
    def real(self): return LP({k: mpc(v.real) for k, v in self.c.items()})
    def clean(self, tol=None):
        tol = tol or mpf(10) ** (-mp.dps + 8)
        return LP({k: v for k, v in self.c.items() if abs(v) > tol})
    def at(self, Nc, Nf, NFg=0):
        return sum(v * mpf(Nc) ** k[0] * mpf(Nf) ** k[1] * mpf(NFg) ** k[2] for k, v in self.c.items())
    def __repr__(self):
        return " + ".join("(%s)*Nc^%d*Nf^%d*NFg^%d" % (mp.nstr(v, 15), k[0], k[1], k[2]) for k, v in sorted(self.c.items())) or "0"

NC = LP.mono((1, 0, 0)); NF = LP.mono((0, 1, 0)); NFG = LP.mono((0, 0, 1))
CA = NC; CF = (NC * NC - 1) / (2 * NC)

# ---------------- the amplitude file ----------------
_RULES = None; _GLIST = []; _GIDX = {}
def _load():
    global _RULES
    if _RULES is not None: return
    s = open(DECAY).read().replace("\\\n", "")
    s = re.sub(r"\s+", " ", s).strip()
    assert s[0] == "{" and s[-1] == "}"
    s = s[1:-1]
    idx = [(m.start(), m.end(), m.group(1), int(m.group(2)), int(m.group(3)), m.group(4))
           for m in re.finditer(r'(alpha|beta|gamma|delta)\[(\d), (\d), "([A-Z]+)"\] -> ', s)]
    def gsub(m):
        parts = [x.strip() for x in m.group(1).split(",")]
        key = (parts[-1], tuple(parts[:-1]))
        if key not in _GIDX: _GIDX[key] = len(_GLIST); _GLIST.append(key)
        return "g%d_" % _GIDX[key]
    rules = {}
    for n, (a, b, nm, i, lp, tag) in enumerate(idx):
        if nm not in ("alpha", "gamma"): continue
        e = s[b:(idx[n + 1][0] if n + 1 < len(idx) else len(s))].strip().rstrip(",").strip()
        e = re.sub(r"G\[([^\[\]]*)\]", gsub, e)
        e = e.replace("Zeta[3]", "zeta3")
        assert "[" not in e, e[:200]
        e = e.replace("^", "**")
        e = re.sub(r"\*\*(\d+)", lambda m: "**@%s@" % m.group(1), e)
        e = re.sub(r"(?<![\w@.])(\d+)(?![\w@.])", r"R(\1)", e)
        e = e.replace("@", "")
        rules[(nm, i, lp, tag)] = compile(e, "<%s%d_%d%s>" % (nm, i, lp, tag), "eval")
    _RULES = rules

def _big(fn):
    """run fn in a thread with a large stack (compilation of long sums)."""
    out = {}
    def w():
        try: out["v"] = fn()
        except BaseException as ex: out["e"] = ex
    sys.setrecursionlimit(1000000); threading.stack_size(512 * 1024 * 1024)
    th = threading.Thread(target=w); th.start(); th.join()
    if "e" in out: raise out["e"]
    return out["v"]

# ---------------- kinematics, continuation ----------------
def mdot(a, b): return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
def vadd(a, b, cb=1): return [a[i] + cb * b[i] for i in range(4)]
def vscale(a, c): return [c * x for x in a]

def frame(s, t):
    s = mpf(s); t = mpf(t)
    Ep = (1 + s) / 2; kz = -(1 + t) / 2; E1 = kz + (1 + s + t) / (1 + s); kT = sqrt(E1 ** 2 - kz ** 2)
    p = [Ep, 0, 0, Ep]; q = [mpf(0), 0, 0, mpf(-1)]; k1 = [E1, kT, 0, kz]; k2 = vadd(vadd(p, q), k1, -1)
    return dict(p=p, q=q, k1=k1, k2=k2, eL=[mpf(1), 0, 0, 0], eX=[mpf(0), 1, 0, 0], eY=[mpf(0), 0, 1, 0],
                eOutX=[mpf(0), kz / E1, 0, -kT / E1], eOutY=[mpf(0), 0, 1, 0], Ep=Ep)

def region(ch, s, t):
    """all-outgoing momenta of V -> qbar(p1) q(p2) g(p3) for the channel, the end point of the continuation and its side rules.
    Hqq: gamma* q(p) -> q(k1) g(k2):  p1 = -p, p2 = k1, p3 = k2   (x, y, z) = (-u, -t, -s)/Q^2
    Hqg: gamma* q(p) -> g(k1) q(k2):  p1 = -p, p2 = k2, p3 = k1   (x, y, z) = (-t, -u, -s)/Q^2
    Hgq: gamma* g(p) -> q(k1) qbar(k2): p1 = k2, p2 = k1, p3 = -p (x, y, z) = (-s, -t, -u)/Q^2      (u = -Q^2 - s - t)
    """
    s = mpf(s); t = mpf(t); u = -1 - s - t; f = frame(s, t); ipi = mpc(0, pi)
    if ch == "Hqq":
        P = (vscale(f["p"], -1), f["k1"], f["k2"]); x, y, z = -u, -t, -s
    elif ch == "Hqg":
        P = (vscale(f["p"], -1), f["k2"], f["k1"]); x, y, z = -t, -u, -s
    else:
        P = (f["k2"], f["k1"], vscale(f["p"], -1)); x, y, z = -s, -t, -u
    if ch in ("Hqq", "Hqg"):
        # path s12 = a e^(i th), s13 = b e^(i th), s23 = c:  Im y > 0, Im z < 0, Im x > 0
        lny = log(y); lnz = log(-z) - ipi; lnx = log(x)
        zs = {}                                   # z-plane: letter/z, limit side of Im
        if 0 < (-y) / z < 1: zs[-y] = -1          # -y/z = -(b/c) e^(i th) -> b/c from below
        if 0 < (1 - y) / z < 1: zs[1 - y] = +1    # (1-y)/z = 1 + (a/c) e^(i th) -> 1 - a/c from above
        ys = {mpf(1): -1} if y > 1 else {}        # 1/y from below
    else:
        # path s13 = b e^(i th), s23 = a e^(i th), s12 = c:  Im y > 0, Im z > 0, Im x < 0
        lny = log(y); lnz = log(z); lnx = log(-x) - ipi
        zs = {}
        if z > 1: zs[mpf(1)] = -1                 # 1/z from below
        if 0 < (1 - y) / z < 1: zs[1 - y] = -1    # (1-y)/z = 1 + (c/a) e^(-i th) -> 1 - c/a from below
        ys = {mpf(1): -1} if y > 1 else {}
    return dict(ch=ch, s=s, t=t, P=P, x=x, y=y, z=z, lnx=lnx, lny=lny, lnz=lnz, zs=zs, ys=ys, f=f)

def omegas(R, nodes=200):
    """helicity coefficients alpha_i, gamma_i (i = 1..3), loops 0..2, non-singlet + NFg * singlet, at mu^2 = q^2 = -1."""
    _load()
    y, z = R["y"], R["z"]
    Ez = gpl.GPL(z, R["lnz"], sides=R["zs"], n=nodes); Ey = gpl.GPL(y, R["lny"], sides=R["ys"], n=nodes)
    let = {"0": 0, "1": mpf(1), "-y": -y, "1 - y": 1 - y}
    ns = {"R": mpf, "I": mpc(0, 1), "Pi": +pi, "zeta3": zeta(3), "y": y, "z": z, "q2": mpf(-1), "Nc": NC, "Nf": NF}
    for k, (var, word) in enumerate(_GLIST):
        ns["g%d_" % k] = (Ez if var == "z" else Ey).G(tuple(let[w] for w in word))
    out = {}
    for (nm, i, lp, tag), code in _RULES.items():
        v = eval(code, {"__builtins__": {}}, ns)
        v = v if isinstance(v, LP) else LP.num(v)
        if tag == "PS": v = v * NFG
        out[(nm, i, lp)] = out.get((nm, i, lp), LP()) + v
    return out

# ---------------- evolution mu0^2 = q^2 -> mu^2 ----------------
def evolve(Om, R, lnmu2):
    """Om[(nm,i,loop)] at mu0^2 = q^2 = e^(i pi) Q^2 -> coefficients at real mu^2 (lnmu2 = ln(mu^2/Q^2)); alpha_s/(2 pi) expansion."""
    ipi = mpc(0, pi); z3 = zeta(3); p2 = pi ** 2
    b0 = CA * mpf(11) / 6 - NF / 3
    b1 = CA * CA * mpf(17) / 6 - CA * NF * mpf(5) / 6 - CF * NF / 2
    gc0 = LP.num(2); gc1 = CA * (mpf(67) / 9 - p2 / 3) - NF * mpf(10) / 9
    gq0 = CF * mpf(-3) / 2
    gq1 = CF * CF * (mpf(-3) / 8 + p2 / 2 - 6 * z3) + CF * CA * (mpf(-961) / 216 - 11 * p2 / 24 + mpf(13) / 2 * z3) + CF * NF * (mpf(65) / 108 + p2 / 12)
    gg0 = -b0
    gg1 = CA * CA * (mpf(-173) / 27 + 11 * p2 / 72 + z3 / 2) + CA * NF * (mpf(32) / 27 - p2 / 36) + CF * NF / 2
    L12 = -R["lnx"] + ipi; L13 = -R["lny"] + ipi; L23 = -R["lnz"] + ipi         # log(-mu0^2/s_ij) at mu0^2 = q^2
    def Gam(gc, gq, gg): return CF * gc * (-L12) - CA * gc * (-L12 + L23 + L13) / 2 + gq * 2 + gg
    G0 = Gam(gc0, gq0, gg0); G1 = Gam(gc1, gq1, gg1)
    G0p = -(gc0 * (CF * 2 + CA)); G1p = -(gc1 * (CF * 2 + CA))
    lam = (mpf(lnmu2) - ipi) / 2
    out = {}
    for nm in ("alpha", "gamma"):
        for i in (1, 2, 3):
            O0, O1, O2 = Om[(nm, i, 0)], Om[(nm, i, 1)], Om[(nm, i, 2)]
            k1 = (G0 + b0) * lam + G0p * (lam ** 2 / 2)
            n1 = O1 + O0 * k1
            k2 = (G1 + b1) * lam + G1p * (lam ** 2 / 2) + (G0 + b0 * 3) * (G0 + b0) * (lam ** 2 / 2) \
                 + ((G0 + b0 * 3) * G0p / 6 + G0p * (G0 + b0) / 3) * lam ** 3 + G0p * G0p * (lam ** 4 / 8)
            n2 = O2 + O0 * k2 + O1 * ((G0 + b0 * 3) * lam + G0p * (lam ** 2 / 2))
            out[(nm, i, 0)] = O0; out[(nm, i, 1)] = n1; out[(nm, i, 2)] = n2
    return out

def formfactors(Om, R):
    """F_1..F_6 of eq. (2.9) of 2211.13596 from alpha_i, gamma_i (HelicityCoeffs_Vgqq.m inverted), per loop order."""
    s12, s13, s23 = -R["x"], -R["y"], -R["z"]                # q^2 = -1
    F = {}
    for lp in (0, 1, 2):
        a1, a2, a3 = (Om[("alpha", i, lp)] for i in (1, 2, 3)); g1, g2, g3 = (Om[("gamma", i, lp)] for i in (1, 2, 3))
        F1 = -a1; F3 = (a3 - g3) / 4; F6 = (a3 + g3) * (-s23 / (4 * s12))
        F2 = a2 + F1 - F6 * (2 / s23)
        F5 = (g1 * s23 - F2 * s13) / 2 + F3
        F4 = F5 - F6 - (g2 * s23 - (F2 - F1) * s13) / 2
        F[lp] = [F1, F2, F3, F4, F5, F6]
    return F

# ---------------- Dirac algebra (representation of the reference: s02_define_spin_basis.wls) ----------------
def _m(rows): return [[mpc(v) for v in r] for r in rows]
def mmul(A, B): return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
def madd(A, B, c=1): return [[A[i][j] + c * B[i][j] for j in range(4)] for i in range(4)]
def msc(A, c): return [[c * A[i][j] for j in range(4)] for i in range(4)]
def mtr(A): return A[0][0] + A[1][1] + A[2][2] + A[3][3]
_i = mpc(0, 1)
_sig = [[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -_i], [_i, 0]], [[1, 0], [0, -1]]]
G0m = _m([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
def _gsp(k):
    S = _sig[k]
    return _m([[0, 0, S[0][0], S[0][1]], [0, 0, S[1][0], S[1][1]], [-S[0][0], -S[0][1], 0, 0], [-S[1][0], -S[1][1], 0, 0]])
GAM = [G0m, _gsp(1), _gsp(2), _gsp(3)]
G5 = msc(mmul(mmul(GAM[0], GAM[1]), mmul(GAM[2], GAM[3])), _i)
def slash(v):
    M = msc(GAM[0], v[0])
    for k in (1, 2, 3): M = madd(M, GAM[k], -v[k])
    return M
def numerators(r, sx, sy):
    """(U, X, Y, H) insertions for a massless quark of momentum r with transverse axes sx, sy."""
    rs = slash(r)
    return [rs, mmul(G5, mmul(slash(sx), rs)), mmul(G5, mmul(slash(sy), rs)), mmul(G5, rs)]

def tensors(P, e4, e3):
    """the six parity-even structures contracted with a photon vector e4 and a gluon vector e3 (e3.p3 = e3.p2 = 0, e4.q = 0)."""
    p1, p2, p3 = P; s3 = slash(p3)
    return [msc(s3, mdot(p1, e4) * mdot(p1, e3)), msc(s3, mdot(p2, e4) * mdot(p1, e3)), msc(s3, mdot(e4, e3)),
            msc(slash(e3), mdot(p1, e4)), msc(slash(e3), mdot(p2, e4)), msc(slash(e4), mdot(p1, e3))]

_PST = [[[1, 0], [0, 1]], [[1, 0], [0, -1]], [[0, 1], [1, 0]], [[0, -_i], [_i, 0]]]     # gluon Stokes tensors (U, X, Y, H), axes (X, Y)

def structure(R):
    """S[proj][j][i][a][b] = sum over photon/gluon contractions of Tr[N_out T_a N_in T_b], proj in (G, PP);
    j = outgoing label, i = incoming label (U, X, Y, H); a, b = form-factor indices."""
    ch = R["ch"]; f = R["f"]; P = R["P"]; p, k1, k2 = f["p"], f["k1"], f["k2"]
    def gauge(e, pg, ref):       # shift a polarization vector of the gluon pg so that e.ref = 0
        return vadd(e, pg, -mdot(e, ref) / mdot(pg, ref))
    if ch == "Hqq":
        # unobserved gluon k2: two real unit vectors orthogonal to k2 and to p2 = k1
        eA = gauge(gauge(f["eY"], k2, k1), k2, k1)
        v = vadd(p, k1, -mdot(p, k2) / mdot(k1, k2)); v = vadd(v, k2, -mdot(p, k1) / mdot(k1, k2))    # orthogonal to k1 and k2
        eB = vscale(v, 1 / sqrt(-mdot(v, v)))
        axes = [eA, eB]; Sg = {(0, 0): [[1, 0], [0, 1]]}
        Nout = numerators(k1, f["eOutX"], f["eOutY"]); Nin = [msc(M, mpf(1) / 2) for M in numerators(p, f["eX"], f["eY"])]
        combos = [(j, i, Nout[j], Nin[i], [[1, 0], [0, 1]]) for j in range(4) for i in range(4)]
    elif ch == "Hqg":
        axes = [gauge(f["eOutX"], k1, k2), gauge(f["eOutY"], k1, k2)]
        Nin = [msc(M, mpf(1) / 2) for M in numerators(p, f["eX"], f["eY"])]; k2s = slash(k2)
        combos = [(j, i, k2s, Nin[i], [[_PST[j][b][a] for b in range(2)] for a in range(2)]) for j in range(4) for i in range(4)]
    else:
        axes = [gauge(f["eX"], p, k1), gauge(f["eY"], p, k1)]
        Nout = numerators(k1, f["eOutX"], f["eOutY"]); k2s = slash(k2)
        combos = [(j, i, Nout[j], k2s, [[_PST[i][a][b] / 2 for b in range(2)] for a in range(2)]) for j in range(4) for i in range(4)]
    phot = [(f["eL"], 1, f["Ep"] ** 2), (f["eX"], -1, 0), (f["eY"], -1, 0)]     # vector, metric sign (G), weight (PP)
    T = {(m, a): tensors(P, phot[m][0], axes[a]) for m in range(3) for a in range(2)}
    S = {"G": {}, "PP": {}}
    for (j, i, No, Ni, St) in combos:
        g = [[mpc(0)] * 6 for _ in range(6)]; pp = [[mpc(0)] * 6 for _ in range(6)]
        for m in range(3):
            for a in range(2):
                for b in range(2):
                    if St[a][b] == 0: continue
                    for ia in range(6):
                        left = mmul(mmul(No, T[(m, a)][ia]), Ni)
                        for ib in range(6):
                            tr = mtr(mmul(left, T[(m, b)][ib])) * St[a][b]
                            g[ia][ib] += phot[m][1] * tr; pp[ia][ib] += phot[m][2] * tr
        S["G"][(j, i)] = g; S["PP"][(j, i)] = pp
    return S

def hard(ch, s, t, lnmu2=0, nodes=200):
    """W[F][(j,i)][(l,m)] = F-projection of sum_ab F_a^(l) conj(F_b^(m)) S_ab, F in (F1, F2); orders l, m = 0, 1, 2.
    H = N [ W00 + a' 2 Re W01 + a'^2 (W11 + 2 Re W02) ], a' = alpha_s/(2 pi)."""
    R = region(ch, s, t)
    Om = _big(lambda: omegas(R, nodes))
    Om = evolve(Om, R, lnmu2)
    F = formfactors(Om, R); S = structure(R)
    xh = 1 / (1 + mpf(s))
    W = {"F1": {}, "F2": {}}
    for pr in S["G"]:
        for (l, m) in ((0, 0), (0, 1), (1, 1), (0, 2)):
            g = LP(); pp = LP()
            for a in range(6):
                for b in range(6):
                    if S["G"][pr][a][b] == 0 and S["PP"][pr][a][b] == 0: continue
                    ff = F[l][a] * F[m][b].conj()
                    g = g + ff * S["G"][pr][a][b]; pp = pp + ff * S["PP"][pr][a][b]
            W["F1"].setdefault(pr, {})[(l, m)] = g * (-mpf(1) / 2) + pp * (2 * xh ** 2)
            W["F2"].setdefault(pr, {})[(l, m)] = pp * (12 * xh ** 3) - g * xh
    return W, R, Om

if __name__ == "__main__":
    mp.dps = int(os.environ.get("DPS", "30"))
    ch = sys.argv[1]; s = mpf(sys.argv[2]) if "/" not in sys.argv[2] else mpf(sys.argv[2].split("/")[0]) / mpf(sys.argv[2].split("/")[1])
    t = mpf(sys.argv[3]) if "/" not in sys.argv[3] else mpf(sys.argv[3].split("/")[0]) / mpf(sys.argv[3].split("/")[1])
    W, R, Om = hard(ch, s, t)
    for F in ("F1", "F2"):
        for pr, d in sorted(W[F].items()):
            w00 = d[(0, 0)].clean()
            if not w00.c and not d[(0, 1)].real().clean().c: continue
            print(ch, F, pr, "W00 =", w00, "| 2ReW01 =", (d[(0, 1)].real() * 2).clean())
