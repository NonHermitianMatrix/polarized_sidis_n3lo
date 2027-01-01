# read_wxf.py: reader of the WXF format
# read_wxf.py (2026-12-31): minimal reader of WXF blocks (Wolfram exchange format) as plain data; symbols and functions become tuples ('name', args...).
import struct, zlib, re
import numpy as np
DAT = '/path/to/workdir/detector_test/nnlo/cl3/zenodo_25620535/x/SIDIS/Data/'
IDX = {m.group(1): (m.group(2), int(m.group(3)), int(m.group(4))) for m in re.finditer(r'"(\w+)"->\{"([A-Za-z]+)",(\d+),(\d+),"', open(DAT+'SIDIS.wl').read())}
NT = {0: 'i1', 1: '<i2', 2: '<i4', 3: '<i8', 16: 'u1', 17: '<u2', 18: '<u4', 19: '<u8', 34: '<f4', 35: '<f8', 51: '<c8', 52: '<c16'}
def parse(b):
    p = 0
    def var():
        nonlocal p; r = 0; s = 0
        while True:
            c = b[p]; p += 1; r |= (c & 127) << s; s += 7
            if c < 128: return r
    def tok():
        nonlocal p; t = chr(b[p]); p += 1
        if t == 'C': v = struct.unpack_from('b', b, p)[0]; p += 1; return v
        if t == 'j': v = struct.unpack_from('<h', b, p)[0]; p += 2; return v
        if t == 'i': v = struct.unpack_from('<i', b, p)[0]; p += 4; return v
        if t == 'L': v = struct.unpack_from('<q', b, p)[0]; p += 8; return v
        if t == 'r': v = struct.unpack_from('<d', b, p)[0]; p += 8; return v
        if t in 'SsIRB': n = var(); v = b[p:p+n]; p += n; return v if t == 'B' else int(v) if t == 'I' else v.decode() if t == 'S' else (('sym', v.decode()) if t == 's' else ('real', v.decode()))
        if t in '\xc1\xc2':
            ty = b[p]; p += 1; r = var(); d = [var() for _ in range(r)]; n = int(np.prod(d)); a = np.frombuffer(b, NT[ty], n, p).reshape(d); p += a.nbytes; return a
        if t == 'f': n = var(); h = tok(); a = [tok() for _ in range(n)]; return a if h == ('sym', 'List') else (h[1] if h[0] == 'sym' else h, *a)
        if t == 'A':
            n = var(); d = {}
            for _ in range(n): p += 1; k = tok(); d[k if not isinstance(k, list) else tuple(k)] = tok()
            return d
        raise ValueError('token %r at %d' % (t, p))
    return tok()
def block(key):
    f, i, n = IDX[key]
    with open(DAT+f+'.wxf', 'rb') as h: h.seek(i); b = h.read(n)
    k = b.index(b':'); return parse(zlib.decompress(b[k+1:]) if b'C' in b[:k] else b[k+1:])
if __name__ == '__main__':
    import collections; print(collections.Counter(re.sub(r'\d+$', '', k.split('__')[0]) for k in IDX).most_common(40))
    for k in ('Start0', 'DE0', 'Pair0', 'Poly0'): v = block(k); print(k, type(v), len(v), str(v[0])[:300], '...', str(v[-1])[:200])
