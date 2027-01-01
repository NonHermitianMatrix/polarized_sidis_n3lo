# rename_series_output.py: Helper of the two scripts above.
# rename_series_output.py <in> <out> (2026-12-25): output names ORDER[<name>,x^0] of the series route (y127_ser.sh) -> <name>, the format of
# coefficients_at_point.sh dir.  A term at another order in x must be 0 (K is regular at the point); anything else stops with an error.
import re, sys
n0 = 0
with open(sys.argv[2], 'w') as fo:
    for ent in open(sys.argv[1]).read().split(';'):
        if '=' not in ent:
            if ent.strip(): sys.exit('unexpected text: ' + ent.strip()[:60])
            continue
        name, ex = ent.split('=', 1)
        m = re.match(r'\s*ORDER\[(.*),x\^(-?\d+)\]\s*$', name, re.S)
        if not m: sys.exit('unexpected name: ' + name.strip()[:80])
        if m.group(2) == '0':
            fo.write(m.group(1) + ' =' + ex + ';\n'); n0 += 1
        elif ex.strip() != '0': sys.exit('non-zero term at x^%s: %s' % (m.group(2), m.group(1)[:70]))
if n0 == 0: sys.exit('no rows')
print('rows written:', n0)
