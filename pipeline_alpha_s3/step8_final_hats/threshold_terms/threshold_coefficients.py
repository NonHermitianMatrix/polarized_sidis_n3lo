#!/usr/bin/env python3
# threshold_coefficients.py: coefficients of the distributions L0 ... L3 at s23 = 0 from the published jet and soft functions
# threshold_coefficients.py (2026-12-23, notes 245(i)): the distribution terms at s23 -> 0 of the O(alpha_s^3) hats, all channels with a Born term
# (Hqq, Hqg, Hgq), all colour factors and all spin pairs, in closed form in (s, t, Q, mu, B).
#
# Formula (notes items 26, 46; Laplace variable nu, l = ln(1/(e^gammaE nu))):
#   D~ = (H0 + a H1 + a^2 H2) j~(L_J) s~(L_S),   a = alpha_s/(4 pi),
#   L_J = l - ln mu^2,   L_S = l + (1/2) ln(sigma/(S_p S_1)) - ln mu,   sigma = Q^2+s+t, S_p = -t, S_1 = s,
#   j~ = jet function of the recoiling parton J (gluon for Hqq, quark for Hqg and Hgq), s~ = soft function with C_s = (C_a + C_b - C_J)/2;
#   their l-dependence follows from the anomalous dimensions (two loops), the one-loop constants are 7 - 2 pi^2/3 (quark jet, x C_F),
#   (67/9 - 2 pi^2/3) C_A - (20/9) T_F n_f (gluon jet), pi^2 C_s (soft).
#   l^n  <->  d^n/d eta^n [ E(eta) B^eta ( delta(s23) + sum_k eta^(k+1)/k! [ln^k(s23/B)/s23]_+ ) ] at eta = 0,
#   E(eta) = exp(-zeta2 eta^2/2 + zeta3 eta^3/3 - zeta4 eta^4/4).
# Input: the O(alpha_s^2) hats (Delta, L0, L1 of nlo2/hats_final/H*_hat.m).  H0 from L1, H1 from Delta; L0 is the check of the
#   dictionary (exact, symbolic).  Output: L0..L3 of O(alpha_s^3) and Delta minus the two-loop hard function.
# usage: python3 threshold_coefficients.py [out.m]
import re, sys, os
import sympy as sp

HD = os.environ.get("ALPHA_S2_DIR") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "results", "alpha_s2")

# ---------- parser of the hat files ----------
def parse_assoc(s, i):
    """s[i:] starts with '<|'; returns (dict key->value, index after '|>'); values are dicts or raw strings."""
    assert s.startswith("<|", i); i += 2; out = {}
    while True:
        while s[i] in " ,": i += 1
        if s.startswith("|>", i): return out, i + 2
        k0 = i; d = 0
        while not (d == 0 and s.startswith(" -> ", i)):
            if s[i] in "{[(": d += 1
            elif s[i] in "}])": d -= 1
            i += 1
        key = s[k0:i].strip().strip('"'); i += 4
        while s[i] == " ": i += 1
        if s.startswith("<|", i):
            val, i = parse_assoc(s, i)
        else:
            v0 = i; d = 0
            while True:
                if s[i] == '"':
                    i = s.index('"', i + 1)
                elif s[i] in "{[(": d += 1
                elif s[i] in "}])": d -= 1
                elif d == 0 and (s[i] == "," or s.startswith("|>", i)): break
                i += 1
            val = s[v0:i].strip()
        out[key] = val

def load(ch):
    s = open(os.path.join(HD, "hats_alpha_s2_" + ch[1:] + ".m")).read().replace("\\\n", "")
    s = re.sub(r"\s+", " ", s)
    return parse_assoc(s, s.index("<|"))[0]

Q, s_, t_, N, Nf, P, aS, eq = sp.symbols("Q s t N Nf P alphaS eq", positive=True)
lB, lmu, lQ, lmt, ls, lu, lQs, lQt = sp.symbols("lB lmu lQ lmt ls lu lQs lQt")   # ln B, ln mu, ln Q, ln(-t), ln s, ln(Q^2+s+t), ln(Q^2+s), ...
z2, z3, z4 = sp.symbols("z2 z3 z4")
LOGS = {}      # raw 'LG[..]' / 'LI[..]' string -> symbol
def logsym(raw):
    raw = raw.replace(" ", "")
    fixed = {"LG[B]": lB, "LG[mu]": lmu, "LG[Q]": lQ, "LG[-t]": lmt, "LG[s]": ls, "LG[Q^2+s+t]": lu, "LG[Q^2+s]": lQs}
    if raw in fixed: return fixed[raw]
    if raw not in LOGS: LOGS[raw] = sp.Symbol("w%d" % len(LOGS))
    return LOGS[raw]

def tosym(txt):
    txt = re.sub(r"L[GI]\[[^\[\]]*\]", lambda m: str(logsym(m.group(0))), txt)
    assert "[" not in txt, txt[:200]
    txt = txt.replace("^", "**").replace("SUNN", "N").replace("cPi", "P")
    return sp.sympify(txt, locals={"Q": Q, "s": s_, "t": t_, "N": N, "Nf": Nf, "P": P, "alphaS": aS, "eq": eq,
                                   "lB": lB, "lmu": lmu, "lQ": lQ, "lmt": lmt, "ls": ls, "lu": lu, "lQs": lQs,
                                   **{str(v): v for v in LOGS.values()}})

def slot(d):
    """association {mono, p} -> value  =>  sympy expression (p = 0 in the distribution slots)."""
    tot = 0
    for k, v in d.items():
        m = re.match(r"\{(.*), (-?\d+)\}$", k); assert m and m.group(2) == "0", k
        tot += tosym(m.group(1)) * tosym(v)
    return tot

# ---------- universal functions ----------
CA = N; CF = (N**2 - 1) / (2 * N); TF = sp.Rational(1, 2)
b0 = sp.Rational(11, 3) * CA - sp.Rational(4, 3) * TF * Nf
pi2 = 6 * z2
l = sp.Symbol("l"); a = sp.Symbol("a")
def cusp1(C): return 4 * C * ((sp.Rational(67, 9) - pi2 / 3) * CA - sp.Rational(20, 9) * TF * Nf)
def jet(kind, L):
    if kind == "q":
        C = CF; g0 = -3 * CF; c1 = CF * (7 - 2 * pi2 / 3)
        g1 = CF**2 * (-sp.Rational(3, 2) + 2 * pi2 - 24 * z3) + CF * CA * (-sp.Rational(1769, 54) - 11 * pi2 / 9 + 40 * z3) \
             + CF * TF * Nf * (sp.Rational(242, 27) + 4 * pi2 / 9)
    else:
        C = CA; g0 = -b0; c1 = CA * (sp.Rational(67, 9) - 2 * pi2 / 3) - sp.Rational(20, 9) * TF * Nf
        g1 = CA**2 * (-sp.Rational(1096, 27) + 11 * pi2 / 9 + 16 * z3) + CA * TF * Nf * (sp.Rational(368, 27) - 4 * pi2 / 9) + 4 * CF * TF * Nf
    G0 = 4 * C; G1 = cusp1(C)
    one = G0 / 2 * L**2 + g0 * L + c1
    two = -b0 * G0 / 6 * L**3 + (G1 - b0 * g0) / 2 * L**2 + (g1 - b0 * c1) * L          # ln j~ at a^2, constant c2J left out
    return one, two + one**2 / 2
def soft(Cs, L):
    G0 = 4 * Cs; G1 = cusp1(Cs); c1 = Cs * pi2
    g1 = Cs * CA * (28 * z3 - sp.Rational(808, 27) + 11 * pi2 / 9) + Cs * Nf * TF * (sp.Rational(224, 27) - 4 * pi2 / 9)
    one = 2 * G0 * L**2 + c1
    two = -sp.Rational(4, 3) * G0 * b0 * L**3 + 2 * G1 * L**2 + 2 * (g1 - b0 * c1) * L   # ln s~ at a^2, constant c2S left out
    return one, two + one**2 / 2

eta = sp.Symbol("eta")
Eser = sp.series(sp.exp(-z2 * eta**2 / 2 + z3 * eta**3 / 3 - z4 * eta**4 / 4) * sp.exp(eta * lB), eta, 0, 6).removeO()
Ecoef = [sp.expand(Eser).coeff(eta, n) for n in range(6)]
def dist(poly_l):
    """polynomial in l -> (Delta, [L0, L1, L2, L3])."""
    c = [sp.expand(poly_l).coeff(l, n) for n in range(5)]
    Dl = sum(c[n] * sp.factorial(n) * Ecoef[n] for n in range(5))
    Ls = [sum(c[n] * sp.factorial(n) / sp.factorial(k) * Ecoef[n - k - 1] for n in range(k + 1, 5)) for k in range(4)]
    return Dl, Ls

CHAN = {"Hqq": ("g", CF - CA / 2, 2 * (CF + CF) - CA), "Hqg": ("q", CA / 2, 2 * (CF + CA) - CF), "Hgq": ("q", CA / 2, 2 * (CA + CF) - CF)}
LJ = l - 2 * lmu
LS = l + (lu - lmt - ls) / 2 - lmu

def rat(e):
    return sp.factor(sp.cancel(sp.together(e)))

def collect_logs(e, gens):
    e = sp.expand(e)
    return sp.collect(e, gens, evaluate=False)

if __name__ == "__main__":
    out = {}
    aval = aS / (4 * P)
    for ch, (jk, Cs, lead) in CHAN.items():
        H = load(ch)
        j1, j2 = jet(jk, LJ); s1, s2 = soft(Cs, LS)
        D1, L1s = dist(j1 + s1)                         # per unit H0, order a
        D2, L2s = dist(j2 + s2 + j1 * s1)               # per unit H0, order a^2
        D1h, L1h = dist(j1 + s1)                        # multiplies H1 at order a^2 (same polynomial)
        for F in ("F1", "F2"):
            pairs = sorted(set(H[F]["Delta"].keys()) | set(H[F]["L1"].keys()))
            for pr in pairs:
                De = slot(H[F]["Delta"].get(pr, {})); L0e = slot(H[F]["L0"].get(pr, {})); L1e = slot(H[F]["L1"].get(pr, {}))
                if De == 0 and L0e == 0 and L1e == 0: continue
                # H0 from L1: L1 = a H0 * L1s[1]
                H0 = rat(L1e / (aval * L1s[1])) if L1e != 0 else sp.Integer(0)
                # check: L0 of the file against the formula
                chk = sp.expand(L0e - aval * H0 * L1s[0])
                gens = [lB, lmu, lQ, lmt, ls, lu, lQs, Nf] + list(LOGS.values())
                cc = collect_logs(chk, gens)
                bad = {k: rat(v) for k, v in cc.items() if rat(v) != 0}
                # H1 from Delta: Delta = a (H1 + H0 D1)  =>  a H1 = Delta - a H0 D1
                aH1 = De - aval * H0 * D1
                res = {"H0": H0, "aH1": aH1, "L0check": bad}
                # O(alpha_s^3): a^2 [H2 + H1 (j1+s1) + H0 (j2+s2+j1 s1)]
                res["L"] = [aval * aH1 * L1h[k] + aval**2 * H0 * L2s[k] for k in range(4)]
                res["DeltaKnown"] = aval * aH1 * D1h + aval**2 * H0 * D2     # Delta^(3) = a^2 H2 (incl. c2J + c2S) + this
                out[(ch, F, pr)] = res
                print(ch, F, pr, "H0 =", sp.factor(H0) if H0 != 0 else 0, "| L0 check:", "OK" if not bad else bad, flush=True)
    import pickle
    pickle.dump({"out": out, "LOGS": {k: str(v) for k, v in LOGS.items()}}, open(sys.argv[1] if len(sys.argv) > 1 else "/tmp/y04.pkl", "wb"))
