# predict_unpolarized.py: prediction at O(alpha_s^3), unpolarized
# predict3.py <s23 num> <s23 den>: O(alpha_s^3) leading-power prediction of F1, F2 at (61/20, -13/25, s23), N = 3, per monomial
import sys, json
from mpmath import mpf, nstr
from tmd_factorization import predict
s, t, y = mpf(61)/20, -mpf(13)/25, mpf(sys.argv[1])/mpf(sys.argv[2]); de = -(s*t+y); x = 1/(1+s); z = (s+1+t-y)/(s+1); q2 = de/(z*(s+1))
p0, p1 = predict(x, z, q2, 0), predict(x, z, q2, 1); out = {}
for ch in p0:
    for m, v in p0[ch][3].items():
        a = 2/z*v; b = 2/z*(p1[ch][3][m] - v)
        for nm, w in ((m, a), ('Nf' if m == '1' else m+'*Nf', b)):
            if abs(w) > mpf(10)**-40: out['%s F1 %s' % (ch, nm)] = nstr(w, 16); out['%s F2 %s' % (ch, nm)] = nstr(2*x*w, 16)
json.dump(out, open('prediction_unpolarized_%so%s.json' % (sys.argv[1], sys.argv[2]), 'w'), indent=1)
print('delta', nstr(de, 4)); [print(' ', k, v) for k, v in out.items() if ' F1 ' in k]
