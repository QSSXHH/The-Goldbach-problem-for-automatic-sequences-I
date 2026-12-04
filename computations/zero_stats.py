# zero_stats.py -- are the zeros as frequent as the main term predicts?  For every pair and class, over even N in [lo, X] with
# I_W(N) > 0, compare the number of zeros of r with the expected number sum_N P_0(N), where P_0 is the probability of r = 0 if every
# representation were an independent draw with the probability delta of the model:
#   a = b, c = c': r = 2 Bin(G/2, delta)  -> P_0 = (1-delta)^(G/2);   a = b, c != c': r = Bin(G/2, 2 delta) -> P_0 = (1-2delta)^(G/2);
#   a != b: P_0 = (1-delta)^G.
# delta = M^W/G for the missing-digit pairs (weighted model (numA:eq:MW)), delta = I_W/D_W otherwise (they agree to 1e-3 there).
# Usage: python -I zero_stats.py X [sets]
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import conv  # noqa: E402
import digits as DG  # noqa: E402
import numA  # noqa: E402

X = int(float(sys.argv[1]))
SETS = sys.argv[2:] or ['TMTM', 'TMRS', 'ZZ', 'MD2', 'MD1']
J = X // 2
T0 = time.time()
isp = DG.sieve(X)
po = bytes(isp[1::2])
copo = bytes(DG.coprime_mask(X, numA.W)[1::2])
G = conv.convolve(po, po, J)
Dst = conv.convolve(copo, copo, J)
need_w = any(S.startswith('MD') for S in SETS)
if need_w:
    from array import array
    numA.WT = array('q', [0]) + array('q', (int(round(numA.KW / math.log(2 * i + 1))) for i in range(1, J)))
    # S_W(N) prefactor as in numA.compute_MW
    cw = numA.C2
    for l in (3, 5, 7):
        cw /= (1 - 1 / (l - 1) ** 2)
    spf = array('l', [0]) * (J + 1)
    for p in range(math.isqrt(J), 1, -1):
        if isp[p]:
            spf[p * p::p] = array('l', [p]) * len(range(p * p, J + 1, p))
    PREF = array('d', [0.0]) * J
    for j in range(J):
        m = j + 1
        while m % 2 == 0:
            m //= 2
        fct = 1.0
        while m > 1:
            p = spf[m] or m
            if p > 7:
                fct *= (p - 1) / (p - 2)
            while m % p == 0:
                m //= p
        PREF[j] = (numA.W / 48) ** 2 * cw * fct / (numA.KW * numA.KW)
print('base arrays %.0fs' % (time.time() - T0), flush=True)
out = {}
lo = 10 ** 4
for S in SETS:
    fa, fb, CA, CB, desc = numA.digit_funcs(S, X)
    ao, bo = bytes(fa[1::2]), bytes(fb[1::2])
    sym = S in ('TMTM', 'ZZ', 'MD2', 'MD1')
    for c in CA:
        for cp in CB:
            Pa = numA.band(numA.cls(ao, c), po)
            Pb = numA.band(numA.cls(bo, cp), po)
            Uas = numA.band(numA.cls(ao, c), copo)
            Ubs = numA.band(numA.cls(bo, cp), copo)
            r = conv.convolve(Pa, Pb, J)
            Is = conv.convolve(Uas, Ubs, J)
            Sw = conv.convolve_int(numA.wvec(Uas), numA.wvec(Ubs), J, 18) if S.startswith('MD') else None
            dec = {}
            surprising = []
            exp_small = [0.0, 0.0]          # sum of P0 over N with P0 < 1e-3, resp. < 1e-4
            for j in range(lo // 2 - 1, J):
                if Is[j] == 0:
                    continue
                N = 2 * j + 2
                g = G[j]
                if Sw is not None:
                    d = PREF[j] * Sw[j] / g
                else:
                    d = Is[j] / Dst[j]
                if sym and c == cp:
                    q, e = 1 - d, g / 2
                elif sym:
                    q, e = 1 - 2 * d, g / 2
                else:
                    q, e = 1 - d, g
                P0 = math.exp(e * math.log(q)) if q > 0 else 0.0
                if P0 < 1e-3:
                    exp_small[0] += P0
                if P0 < 1e-4:
                    exp_small[1] += P0
                k = int(math.log10(N))
                a = dec.setdefault(k, [0, 0.0, 0])
                a[1] += P0
                a[2] += 1
                if r[j] == 0:
                    a[0] += 1
                    if P0 < 1e-3:
                        surprising.append((N, P0, g * d))
            key = '%s_%d%d' % (S, c, cp)
            out[key] = {'by_decade': {str(k): v for k, v in sorted(dec.items())}, 'surprising': surprising[:50],
                        'n_surprising': len(surprising), 'expected_P0_lt_1e-3': exp_small[0], 'expected_P0_lt_1e-4': exp_small[1]}
            print('%s: observed/expected zeros by decade %s; zeros with P0<1e-3: %d (expected %.2f; P0<1e-4 expected %.3f) %s  (%.0fs)' % (
                key, {k: '%d/%.2f' % (v[0], v[1]) for k, v in sorted(dec.items())}, len(surprising), exp_small[0], exp_small[1],
                surprising[:5], time.time() - T0),
                flush=True)
with open(os.path.join(HERE, 'zero_stats_%s%s.json' % (('%.0e' % X).replace('+', ''), ('_' + '_'.join(sys.argv[2:])) if sys.argv[2:] else '')),
          'w', encoding='utf-8') as fh:
    json.dump(out, fh, indent=1)
print('done %.0fs' % (time.time() - T0))
