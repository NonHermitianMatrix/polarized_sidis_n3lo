#!/usr/bin/env python3
# delta_terms_qq_qg_gq.py: the delta(s23) terms of qq, qg and gq
# delta_terms_qq_qg_gq.py (2026-12-23, notes 245(i)): the delta(s23) coefficient of the O(alpha_s^3) hats, channels Hqq, Hqg, Hgq, every spin pair,
# colour symbolic:   Delta3 = DeltaKnown (threshold_coefficients.py: a aH1 UD1 + a^2 H0 UD2) + a^2 [ H2 + H0 (c2J + c2S) ],   a = alpha_s/(4 pi),
#   H2 = N_ch * 4 (W11 + 2 Re W02) from two_loop_hard_function.py (N_ch = H0/W00),
#   c2J, c2S = two-loop constants of ln j~ and ln s~:
#     gluon jet: Becher, Bell, arXiv:1008.1936, eq. for c_2^{J_g} (constant of j~ itself) minus c1^2/2;
#     quark jet: Becher, Neubert, arXiv:hep-ph/0603140, eq. (b0n) for b_0^(2) (constant of j, not of j~) converted with L^n -> I_n(L), minus c1^2/2;
#     soft: Becher, Bell, Marti, arXiv:1201.5572, c_2^S without its C_s^2 pi^4/2 (= c1^2/2).
# usage: python3 delta_terms_qq_qg_gq.py <y04_out.pkl> <channel> <s> <t> [lnmu2] [lnB]      (Q = 1; lnmu2 = ln(mu^2/Q^2), lnB = ln(B/Q^2))
#        env DPS (digits, default 30), NODES (Chebyshev nodes, default 200)
# colour symbols of the output: Nc, Nf, NFg = (sum of the quark charges)/e_q = 1 + cm1 of our files (photon on a closed quark loop)
import sys, pickle, re
import sympy as sp
from mpmath import mp, mpf, mpc, log, pi, polylog, zeta
import two_loop_hard_function as h
from two_loop_hard_function import LP, NC, NF, NFG, CA, CF

def consts(ch):
    z3 = zeta(3); p2 = pi ** 2; p4 = pi ** 4; TFnf = NF / 2
    b0 = CA * mpf(11) / 3 - TFnf * mpf(4) / 3
    def cusp1(C): return C * 4 * (CA * (mpf(67) / 9 - p2 / 3) - TFnf * mpf(20) / 9)
    if ch == "Hqq":          # gluon jet
        c1 = CA * (mpf(67) / 9 - 2 * p2 / 3) - TFnf * mpf(20) / 9
        c2 = CA * CA * (mpf(20215) / 162 - 362 * p2 / 27 - 88 * z3 / 3 + 17 * p4 / 36) + CA * TFnf * (mpf(-1520) / 27 + 134 * p2 / 27 - 16 * z3 / 3) \
             + CF * TFnf * (mpf(-55) / 3 + 16 * z3) + TFnf * TFnf * (mpf(400) / 81 - 8 * p2 / 27)
        Cs = CF - CA / 2
    else:                    # quark jet
        G0 = CF * 4; G1 = cusp1(CF); g0 = CF * (-3); b1 = CF * (7 - p2)
        b2 = CF * CF * (mpf(205) / 8 - 67 * p2 / 6 + 14 * p4 / 15 - 18 * z3) + CF * CA * (mpf(53129) / 648 - 208 * p2 / 27 - 17 * p4 / 180 - 206 * z3 / 9) \
             + CF * TFnf * (mpf(-4057) / 162 + 68 * p2 / 27 + 16 * z3 / 9)
        c1 = b1 + G0 * (p2 / 12)
        c2 = b2 + (g0 * (g0 - b0) + b1 * G0 + G1 - G0 * G0 * (p2 / 6)) * (p2 / 12) - G0 * (g0 - b0 / 3) * z3 + G0 * G0 * (3 * p4 / 160)
        Cs = CA / 2
    c2J = c2 - c1 * c1 / 2
    c2S = Cs * CA * (mpf(2428) / 81 + 335 * p2 / 54 - 22 * z3 / 9 - 14 * p4 / 15) + Cs * TFnf * (mpf(-656) / 81 - 50 * p2 / 27 + 8 * z3 / 9)
    return c2J, c2S, c2

class FileSide:
    """numerical values of the sympy expressions of threshold_coefficients.py at (s, t), Q = 1."""
    def __init__(self, pkl, s, t, lnmu2, lnB=0):
        pk = pickle.load(open(pkl, "rb")); self.out = pk["out"]; mu = mp.exp(mpf(lnmu2) / 2)
        def rawval(raw):
            m = re.match(r"L([GI])\[(.*)\]$", raw); body = m.group(2).replace("^", "**")
            env = {"Q": mpf(1), "s": s, "t": t, "mu": mu, "B": mp.exp(mpf(lnB))}
            if m.group(1) == "G": return log(eval(body, {}, env))
            n, arg = body.split(",", 1); return polylog(int(n), eval(arg, {}, env))
        self.sub = {"Q": 1, "s": s, "t": t, "P": pi, "alphaS": 1, "eq": 1, "lB": mpf(lnB), "lmu": log(mu), "lQ": 0, "lmt": log(-t), "ls": log(s),
                    "lu": log(1 + s + t), "lQs": log(1 + s), "z2": zeta(2), "z3": zeta(3), "z4": zeta(4)}
        for raw, sym in pk["LOGS"].items(): self.sub[sym] = rawval(raw)
        self.syms = [sp.Symbol(k, positive=True) if k in ("Q", "s", "t", "N", "Nf", "P", "alphaS", "eq") else sp.Symbol(k) for k in list(self.sub) + ["N", "Nf"]]
    def lp(self, e, nmin=-4, nmax=4, fmax=2):
        """Laurent polynomial in (N, Nf) of a sympy expression (fit on a grid of integer N, Nf values)."""
        e = sp.sympify(e)
        if e == 0: return LP()
        f = sp.lambdify(self.syms, e, "mpmath"); vals = [self.sub[k] for k in self.sub]
        mons = [(a, b) for a in range(nmin, nmax + 1) for b in range(fmax + 1)]
        pts = [(mpf(n), mpf(m)) for n in range(2, 2 + (nmax - nmin + 1)) for m in range(fmax + 1)]
        A = mp.matrix([[n ** a * m ** b if not (m == 0 and b == 0) else n ** a for (a, b) in mons] for (n, m) in pts])
        rhs = mp.matrix([f(*vals, n, m) for (n, m) in pts])
        sol = mp.lu_solve(A, rhs)
        return LP({(a, b, 0): mpc(sol[k]) for k, (a, b) in enumerate(mons)}).clean(mpf(10) ** (-mp.dps + 14))

def delta3(pkl, ch, s, t, lnmu2=0, lnB=0, nodes=200):
    FS = FileSide(pkl, s, t, lnmu2, lnB)
    W, R, Om = h.hard(ch, s, t, lnmu2, nodes)
    c2J, c2S, _ = consts(ch)
    a = 1 / (4 * pi); res = {}
    H0uu = FS.lp(FS.out[(ch, "F1", "{1, 1}")]["H0"]); nch = H0uu / W["F1"][(0, 0)][(0, 0)].c[(0, 0, 0)]      # LP: colour of the Born times the normalization
    for (c, F, pr), r in sorted(FS.out.items(), key=lambda kv: str(kv[0])):
        if c != ch: continue
        j, i = [int(v) - 1 for v in re.findall(r"\d+", pr)]
        d = W[F][(j, i)]
        H0 = nch * d[(0, 0)].real(); H2 = nch * (d[(1, 1)].real() + d[(0, 2)].real() * 2) * 4
        known = FS.lp(r["DeltaKnown"], -4, 4, 2)
        res[(F, pr)] = dict(known=known, H0=H0, H2=H2, jetsoft=H0 * (c2J + c2S), total=(known + (H2 + H0 * (c2J + c2S)) * a ** 2).clean(mpf(10) ** (-mp.dps + 14)))
    # pairs that are absent from the O(alpha_s^2) files (tree and one-loop interference zero) but start at two loops
    # (T-odd, e.g. Hqg {3, 4}): Delta3 = a^2 H2 alone
    tol = mpf(10) ** (-mp.dps + 14)
    for F in ("F1", "F2"):
        for (j, i), d in sorted(W[F].items()):
            pr = "{%d, %d}" % (j + 1, i + 1)
            if (F, pr) in res: continue
            H2 = (nch * (d[(1, 1)].real() + d[(0, 2)].real() * 2) * 4 * a ** 2).clean(tol)
            if not H2.c: continue
            assert not (nch * d[(0, 0)].real()).clean(tol).c and not (nch * d[(0, 1)].real()).clean(tol).c, (F, pr)
            res[(F, pr)] = dict(known=LP(), H0=LP(), H2=H2, jetsoft=LP(), total=H2)
    return res

if __name__ == "__main__":
    import os
    mp.dps = int(os.environ.get("DPS", "30"))
    fr = lambda x: mpf(x.split("/")[0]) / mpf(x.split("/")[1]) if "/" in x else mpf(x)
    pkl, ch = sys.argv[1], sys.argv[2]; s = fr(sys.argv[3]); t = fr(sys.argv[4]); lnmu2 = fr(sys.argv[5]) if len(sys.argv) > 5 else mpf(0); lnB = fr(sys.argv[6]) if len(sys.argv) > 6 else mpf(0)
    # the quark-jet constant of Becher-Bell (n_f = 5, N = 3): -36.34
    print("quark jet two-loop constant at N=3, nf=5:", mp.nstr(consts("Hqg")[2].at(3, 5).real, 8), "(Becher-Bell quote -36.34)")
    res = delta3(pkl, ch, s, t, lnmu2, lnB, int(os.environ.get("NODES", "200")))
    for (F, pr), r in res.items():
        print(ch, F, pr, "Delta3 =", r["total"])
    if ch == "Hqq" and s == 3 and t == mpf(-1) / 2 and lnmu2 == 0 and lnB == 0:
        G = mpf("-97.557884916982"); PP = mpf("-93.772851304841"); xh = mpf(1) / 4; pref = -9 / (128 * pi ** 4)
        for F, ref in (("F1", pref * (-G / 2 + 2 * xh ** 2 * PP)), ("F2", pref * (12 * xh ** 3 * PP - xh * G))):
            v = res[(F, "{1, 1}")]["total"].c.get((3, 0, 0), 0)
            print("LEADING COLOUR", F, "this:", mp.nstr(v.real, 15), " item 143(f):", mp.nstr(ref, 15), " ratio", mp.nstr(v.real / ref, 15))
