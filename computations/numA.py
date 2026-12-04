# numA.py -- numerics for Conjecture A (automatic Goldbach with both summands prime).
# For each parameter set (a, b) and each class pair (c, c'), and every even N with 6 <= N <= X:
#   r(N)   = #{p < N : p, N-p prime, a(p) = c, b(N-p) = c'}         (ordered: p runs over all primes < N; p = 2 never counts)
#   G(N)   = #{p < N : p, N-p prime}                                (Goldbach count, same normalisation)
#   I2(N)  = #{n < N odd : a(n) = c, b(N-n) = c'}                   (conditional frequency of the digits of N, weight W = 2)
#   I*(N)  = #{n < N : gcd(n(N-n), W) = 1, a(n) = c, b(N-n) = c'},  W = 210, and D*(N) the same without digit condition
#   pi_c(N) = #{p < N odd prime : a(p) = c},  pi(N) = #{p < N odd prime}
# Digit densities: delta1 = pi_c pi'_c' / pi^2 (product of the prime proportions on [0,N)), delta2 = I2/(N/2), delta* = I*/D*.
# Main terms: M0 = 2 C(N) N / log^2 N (Hardy--Littlewood, C(N) = C_2 prod_{p | N, p > 2} (p-1)/(p-2)), M1 = 2 C(N) Int(N),
#   Int(N) = int_2^{N-2} dt/(log t log(N-t)).  Ratios: r/(G delta1), r/(G delta2), r/(G delta*), r/(M0 delta1), r/(M1 delta*).
# All counts are exact integers (convolutions by conv.py); floating point only in the ratios.
# Usage: python -I numA.py X [set ...]     sets: TMTM TMRS S3S3 ZZ MD2 MD1   (default: all)
import json
import math
import os
import sys
import time
from array import array
from itertools import accumulate

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import conv  # noqa: E402
import digits as DG  # noqa: E402

C2 = 0.66016181584686957392781211
W = 210
KW = 10 ** 6                        # scale of the integer weights round(KW / log m)
STRIDE = 1
NORV = False
OUTSFX = ''
TAG = ''
WT, PREF = None, None
SETS = ['TMTM', 'TMRS', 'S3S3', 'ZZ', 'MD2', 'MD1']
T0 = time.time()
LOGF = None


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    LOGF.write(s + '\n')
    LOGF.flush()


def band(x, y):
    """elementwise AND of two 0/1 byte strings of the same length (C speed, via big integers)"""
    n = len(x)
    return (int.from_bytes(x, 'little') & int.from_bytes(y, 'little')).to_bytes(n, 'little')


def cls(v, c):
    """indicator of v == c for a byte string with small values"""
    tab = bytes(1 if i == c else 0 for i in range(256))
    return bytes(v).translate(tab)


def hl_integral(N, m=4000):
    """int_2^{N-2} dt/(log t log(N-t)) = 2 int_2^{N/2}, substitution t = e^u, composite Simpson"""
    a, b = math.log(2.0), math.log(N / 2.0)
    if b <= a:
        return 0.0
    h = (b - a) / m
    s = 0.0
    for k in range(m + 1):
        u = a + k * h
        t = math.exp(u)
        f = t / (u * math.log(N - t))
        s += f * (1 if k in (0, m) else (4 if k % 2 else 2))
    return 2 * s * h / 3


def main():
    global LOGF
    X = int(float(sys.argv[1]))
    assert X % 2 == 0
    global STRIDE, NORV, TAG, OUTSFX
    args = [x for x in sys.argv[2:] if not x.startswith('--')]
    for x in sys.argv[2:]:
        if x.startswith('--stride='):
            STRIDE = int(x.split('=')[1])
        if x == '--noRV':
            NORV = True
        if x.startswith('--out='):
            OUTSFX = x.split('=')[1]
    sets = args or SETS
    tag = '%.0e' % X
    TAG = tag.replace('+', '')
    LOGF = open(os.path.join(HERE, 'numA_%s%s.log' % (tag.replace('+', ''), OUTSFX)), 'w', encoding='utf-8')
    log('numA.py X=%d sets=%s  (python %s)' % (X, ' '.join(sets), sys.version.split()[0]))
    log('self check of the digit functions (brute force, 3300 points):', DG.self_check())
    J = X // 2                      # index j <-> N = 2j+2 (j < J: N <= X); odd n = 2i+1, i < J
    isp = DG.sieve(X)
    po = bytes(isp[1::2])           # odd primes (n=1 is not prime)
    copo = bytes(DG.coprime_mask(X, W)[1::2])
    log('sieve and masks: %.1fs; odd primes < X: %d' % (time.time() - T0, sum(po)))

    # Goldbach count and the denominator D*
    G = conv.convolve(po, po, J)
    Dst = conv.convolve(copo, copo, J)
    log('G and D* convolutions: %.1fs' % (time.time() - T0))
    piall = array('l', accumulate(po))

    # C(N) factor and HL integral (interpolated)
    spf = array('l', [0]) * (J + 1)
    for p in range(isqrt_(J), 1, -1):
        if isp[p]:
            cnt = len(range(p * p, J + 1, p))
            spf[p * p::p] = array('l', [p]) * cnt
    cfac = array('d', [1.0]) * J
    for j in range(J):
        m = j + 1                   # N/2
        while m % 2 == 0:
            m //= 2
        f = 1.0
        while m > 1:
            p = spf[m] or m
            if p > 2:
                f *= (p - 1) / (p - 2)
            while m % p == 0:
                m //= p
        cfac[j] = f
    grid = [int(round(math.exp(x))) // 2 * 2 for x in [math.log(6) + k * (math.log(X) - math.log(6)) / 400 for k in range(401)]]
    grid = sorted(set(max(6, g) for g in grid))
    gl = [math.log(g) for g in grid]
    gv = [hl_integral(g) * math.log(g) ** 2 / g for g in grid]
    log('C(N), HL integral grid: %.1fs' % (time.time() - T0))

    def irat(N):                    # Int(N) log^2 N / N, linear interpolation in log N
        x = math.log(N)
        lo, hi = 0, len(gl) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if gl[mid] <= x:
                lo = mid
            else:
                hi = mid
        if hi == lo:
            return gv[lo]
        w = (x - gl[lo]) / (gl[hi] - gl[lo])
        return gv[lo] * (1 - w) + gv[hi] * w

    M0 = array('d', [0.0]) * J
    M1 = array('d', [0.0]) * J
    lo = 0
    for j in range(2, J):
        N = 2 * j + 2
        lg = math.log(N)
        base = 2 * C2 * cfac[j] * N / (lg * lg)
        M0[j] = base
        while lo + 2 < len(gl) and gl[lo + 1] <= lg:
            lo += 1
        w = (lg - gl[lo]) / (gl[lo + 1] - gl[lo])
        M1[j] = base * (gv[lo] * (1 - w) + gv[lo + 1] * w)
    for N in (1000, 10 ** 5, X):       # check of the incremental interpolation
        assert abs(M1[N // 2 - 1] / M0[N // 2 - 1] - irat(N)) < 1e-9, N
    log('main terms: %.1fs' % (time.time() - T0))

    # the two-sided form of the model of paper 03 with modulus W:
    #   MW(N) = (W/phi(W))^2 * S_W(N) * sum_{m+m'=N, (mm',W)=1, a(m)=c, b(m')=c'} 1/(log m log m'),
    #   S_W(N) = prod_{l not | W}(1-1/(l-1)^2) * prod_{l | N, l not | W}(l-1)/(l-2).
    # The sum is an exact convolution of the integer weights round(KW/log m) (m >= 2), divided by KW^2.
    global WT, PREF
    if NORV:
        WT, PREF = None, None
        log('--noRV: the weighted model MW is not computed')
    else:
        compute_MW(X, J, copo, cfac, G, M0, M1)

    # global Goldbach check: r(N) > 0 for all even N in [6, X]
    gz = [2 * j + 2 for j in range(2, J) if G[j] == 0]
    log('Goldbach check: even N in [6, %d] with G(N)=0: %s' % (X, gz))
    finish(X, J, tag, sets, isp, po, copo, G, Dst, piall, M0, M1)


def compute_MW(X, J, copo, cfac, G, M0, M1):
    global WT, PREF
    WT = array('q', [0]) + array('q', (int(round(KW / math.log(2 * i + 1))) for i in range(1, J)))
    cw = C2
    for l in (3, 5, 7):
        cw /= (1 - 1 / (l - 1) ** 2)
    phiW = sum(1 for i in range(W) if math.gcd(i, W) == 1)
    PREF = array('d', [0.0]) * J
    for j in range(J):
        N = 2 * j + 2
        f = cfac[j]
        for l in (3, 5, 7):
            if N % l == 0:
                f /= (l - 1) / (l - 2)
        PREF[j] = (W / phiW) ** 2 * cw * f / (KW * KW)
    wv = wvec(copo)
    SWall = conv.convolve_int(wv, wv, J, 18)
    del wv
    log('MW for the plain Goldbach problem: %.1fs' % (time.time() - T0))
    for lo_, hi_ in ((10 ** 3, 10 ** 4), (10 ** 5, 10 ** 6), (X // 10, X + 1)):
        qs = [G[j] / (PREF[j] * SWall[j]) for j in range(lo_ // 2 - 1, min(hi_ // 2 - 1, J)) if SWall[j]]
        qm = [G[j] / M1[j] for j in range(lo_ // 2 - 1, min(hi_ // 2 - 1, J))]
        log('  plain Goldbach, N in [%d,%d): G/MW mean %.4f (min %.4f, max %.4f); G/M1 mean %.4f; G/M0 mean %.4f' % (
            lo_, hi_, sum(qs) / len(qs), min(qs), max(qs), sum(qm) / len(qm),
            sum(G[j] / M0[j] for j in range(lo_ // 2 - 1, min(hi_ // 2 - 1, J))) / len(qm)))


def wvec(u):
    """weights WT restricted to the support of the 0/1 byte string u"""
    return array('q', (w if x else 0 for x, w in zip(u, WT)))


class _Zero:
    def __getitem__(self, j):
        return 0


def finish(X, J, tag, sets, isp, po, copo, G, Dst, piall, M0, M1):
    bins = []
    e = 3
    while 10 ** e < X:
        bins.append([10 ** e, min(10 ** (e + 1), X + 1)])
        e += 1
    bins[-1][1] = X + 1
    out = {'X': X, 'W': W, 'bins': bins, 'sets': {}}
    for S in sets:
        out['sets'][S] = run_set(S, X, J, isp, po, copo, G, Dst, piall, M0, M1, bins)
        with open(os.path.join(HERE, 'numA_%s%s.json' % (tag.replace('+', ''), OUTSFX)), 'w', encoding='utf-8') as fh:
            json.dump(out, fh, indent=1)
    log('total time %.1fs' % (time.time() - T0))
    LOGF.close()


def isqrt_(n):
    return math.isqrt(n)


def digit_funcs(S, X):
    if S == 'TMTM':
        t = DG.thue_morse(X)
        return t, t, [0, 1], [0, 1], 'Thue--Morse t(p) and t(N-p)'
    if S == 'TMRS':
        return DG.thue_morse(X), DG.rudin_shapiro(X), [0, 1], [0, 1], 'Thue--Morse t(p) and Rudin--Shapiro r(N-p)'
    if S == 'S3S3':
        s = DG.s3_mod2(X)
        return s, s, [0, 1], [0, 1], 's_3(p) mod 2 and s_3(N-p) mod 2'
    if S == 'ZZ':
        z = DG.zeck_mod3(X)
        return z, z, [0, 1, 2], [0, 1, 2], 'Zeckendorf z(p) mod 3 and z(N-p) mod 3'
    if S in ('MD2', 'MD1'):
        d = DG.missing_digit(X, 7, int(S[2]))
        return d, d, [1], [1], 'base 7, digit %s missing in p and in N-p' % S[2]
    raise ValueError(S)


def run_set(S, X, J, isp, po, copo, G, Dst, piall, M0, M1, bins):
    t1 = time.time()
    fa, fb, CA, CB, desc = digit_funcs(S, X)
    ao, bo = bytes(fa[1::2]), bytes(fb[1::2])
    log('=' * 100)
    log('set %s: %s' % (S, desc))
    res = {'desc': desc, 'pairs': {}}
    # marginal prime proportions, and by p mod 3 (Newman-type bias)
    marg = {}
    for side, f, CC in (('a', fa, CA), ('b', fb, CB)):
        for c in CC:
            ind = cls(f[1::2], c)
            pc = band(ind, po)
            tot = sum(pc)
            # primes by p mod 3 (odd n = 2i+1 lies in the class r3 mod 3 iff i lies in one fixed class mod 3)
            cnt = {1: [0, 0], 2: [0, 0]}
            for r3 in (1, 2):
                i0 = [i for i in range(3) if (2 * i + 1) % 3 == r3][0]
                cnt[r3] = [sum(pc[i0::3]), sum(po[i0::3])]
            marg['%s%d' % (side, c)] = {'count': tot, 'share': tot / sum(po), 'mod3': {str(k): v for k, v in cnt.items()}}
            log('  marginal %s=%d: %d primes (%.5f); p=1 mod 3: %d/%d = %.5f; p=2 mod 3: %d/%d = %.5f' % (
                side, c, tot, tot / sum(po), cnt[1][0], cnt[1][1], cnt[1][0] / cnt[1][1], cnt[2][0], cnt[2][1], cnt[2][0] / cnt[2][1]))
    res['marginal'] = marg
    for c in CA:
        Pa = band(cls(ao, c), po)
        Ua2 = cls(ao, c)
        Uas = band(Ua2, copo)
        pia = array('l', accumulate(Pa))
        for cp in CB:
            Pb = band(cls(bo, cp), po)
            Ub2 = cls(bo, cp)
            Ubs = band(Ub2, copo)
            pib = array('l', accumulate(Pb))
            r = conv.convolve(Pa, Pb, J)
            I2 = conv.convolve(Ua2, Ub2, J)
            Is = conv.convolve(Uas, Ubs, J)
            Sw = _Zero() if NORV else conv.convolve_int(wvec(Uas), wvec(Ubs), J, 18)
            # brute-force check at small and random N
            import random
            rnd = random.Random(1000 * c + cp)
            for N in list(range(6, 400, 2)) + [2 * rnd.randrange(3, min(J, 30000)) for _ in range(40)]:
                j = N // 2 - 1
                br = sum(1 for p in range(3, N, 2) if isp[p] and isp[N - p] and fa[p] == c and fb[N - p] == cp)
                b2 = sum(1 for n in range(1, N, 2) if fa[n] == c and fb[N - n] == cp)
                bs = sum(1 for n in range(1, N, 2) if math.gcd(n * (N - n), W) == 1 and fa[n] == c and fb[N - n] == cp)
                assert (r[j], I2[j], Is[j]) == (br, b2, bs), (S, c, cp, N, r[j], br, I2[j], b2, Is[j], bs)
                if not NORV:
                    bw = sum(WT[(n - 1) // 2] * WT[(N - n - 1) // 2] for n in range(1, N, 2)
                             if math.gcd(n * (N - n), W) == 1 and fa[n] == c and fb[N - n] == cp)
                    assert Sw[j] == bw, (S, c, cp, N, Sw[j], bw)
            res['pairs']['%d%d' % (c, cp)] = analyse(S, c, cp, J, r, G, I2, Is, Dst, pia, pib, piall, M0, M1, bins, Sw)
    log('set %s done in %.1fs' % (S, time.time() - t1))
    return res


def describe_struct(S, N, c, cp):
    """pattern of a structural zero (no admissible integer pair)"""
    if S in ('TMTM', 'TMRS', 'S3S3'):
        b = bin(N)[2:]
        k = N.bit_length() - 1
        tag = 'binary %s' % b
        if N == 1 << k:
            tag += ' = 2^%d' % k
            if S == 'TMTM':
                tag += ' (rigid: t(n)+t(N-n) = %d mod 2, c+c\'=%d)' % ((k + 1) % 2, (c + cp) % 2)
        if S == 'S3S3':
            tag += ' (s_3(n) = n mod 2: classes (c,c\')!=(1,1) are empty for odd n)'
        return tag
    if S == 'ZZ':
        F = [1, 2]
        while F[-1] <= N:
            F.append(F[-1] + F[-2])
        rep, n = [], N
        for i in range(len(F) - 1, -1, -1):
            if F[i] <= n:
                n -= F[i]
                rep.append(i + 2)      # F_2 = 1, F_3 = 2, ...
        return 'Zeckendorf indices %s' % rep
    if S in ('MD1', 'MD2'):
        d, n = [], N
        while n:
            d.append(n % 7)
            n //= 7
        K = len(d)
        tag = 'base 7 %s' % ''.join(str(x) for x in reversed(d))
        for s in (2, -2):
            if N == 2 * 7 ** (K - 1) + s:
                tag += ' = 2*7^%d%+d (predicted)' % (K - 1, s)
        return tag
    return ''


def l_top(N, b=7, a0=1):
    """L_top(N) of CG v2, Section 9 (count matrices, balanced positions)"""
    d, n = [], N
    while n:
        d.append(n % b)
        n //= b
    K = len(d)
    h = (1, 0)
    istar = 0
    for i in range(K - 1, 0, -1):
        t = d[i]
        A = [[0, 0], [0, 0]]
        for be in (0, 1):
            for bp in (0, 1):
                rng = range(0, t - be + 1) if bp == 0 else range(t - be + 1, b)
                A[be][bp] = sum(1 for dd in rng if dd != a0 and t - dd - be + b * bp != a0)
        h = (A[0][0] * h[0] + A[0][1] * h[1], A[1][0] * h[0] + A[1][1] * h[1])
        if istar == 0 and h[0] > 0 and h[1] > 0 and 0.5 <= h[0] / h[1] <= 2:
            istar = i
    return K - 1 - istar


def analyse(S, c, cp, J, r, G, I2, Is, Dst, pia, pib, piall, M0, M1, bins, Sw):
    key = '%d%d' % (c, cp)
    nb = len(bins)
    names = ['R1', 'R2', 'Rs', 'RM0', 'RM1', 'RV']
    pref = PREF if PREF is not None else _Zero()
    sym = S in ('TMTM', 'S3S3', 'ZZ', 'MD2', 'MD1')
    acc = [[[0, 0.0, 0.0, 1e9, -1e9, 0.0, 0.0, 0.0] for _ in names] for _ in range(nb)]  # n, sum, sumsq, min, max, sum r, sum pred, disp
    by3 = [[[0, 0.0] for _ in range(3)] for _ in names]                               # last bin, by N mod 3
    zeros, rpos_noadm = [], []
    struct = 0
    for j in range(2, J):
        N = 2 * j + 2
        rv = r[j]
        isv = Is[j]
        if rv == 0:
            zeros.append((N, I2[j], isv, G[j]))
        if isv == 0:
            struct += 1
            if rv > 0:
                rpos_noadm.append((N, rv))
            continue
        if N < bins[0][0]:
            continue
        if N > 10 ** 7 and j % STRIDE:     # ratio statistics above 10^7 on every STRIDE-th N (zeros are scanned for every N)
            continue
        b = 0
        while N >= bins[b][1]:
            b += 1
        g = G[j]
        pa, pb, pall = pia[j], pib[j], piall[j]
        d1 = pa * pb / (pall * pall)
        d2 = I2[j] / (N / 2)
        ds = isv / Dst[j]
        preds = (g * d1, g * d2, g * ds, M0[j] * d1, M1[j] * ds, pref[j] * Sw[j])
        dens = (d1, d2, ds, d1, ds, ds)
        for k in range(6):
            P = preds[k]
            if P <= 0:
                continue
            q = rv / P
            a = acc[b][k]
            a[0] += 1
            a[1] += q
            a[2] += q * q
            if q < a[3]:
                a[3] = q
            if q > a[4]:
                a[4] = q
            a[5] += rv
            a[6] += P
            dd = dens[k]
            # variance of r given G if the digit pattern of each pair {p, N-p} were an independent draw with the model density:
            # a = b and c = c': r = 2 Bin(G/2, d), var 2Gd(1-d); a = b, c != c': r = Bin(G/2, 2d), var Gd(1-2d); a != b: Gd(1-d)
            if sym and c == cp:
                V = 2 * P * (1 - dd)
            elif sym:
                V = P * (1 - 2 * dd)
            else:
                V = P * (1 - dd)
            if V > 0:
                a[7] += (rv - P) * (rv - P) / V
            if b == nb - 1:
                by3[k][N % 3][0] += 1
                by3[k][N % 3][1] += q
    # zeros: classify
    zl = []
    for (N, i2, isv, g) in zeros:
        j = N // 2 - 1
        E = g * isv / Dst[j] if Dst[j] else 0.0
        if isv == 0:
            kind = 'struct' if i2 == 0 else 'struct-W'
            desc = describe_struct(S, N, c, cp)
        else:
            kind = 'small' if E < 20 else 'UNEXPLAINED'
            desc = describe_struct(S, N, c, cp) if S in ('MD1', 'MD2', 'ZZ') else ''
        lt = l_top(N, 7, int(S[2])) if S in ('MD1', 'MD2') else None
        zl.append({'N': N, 'I2': i2, 'Is': isv, 'G': g, 'E': round(E, 3), 'kind': kind, 'desc': desc, 'Ltop': lt})
    kinds = {}
    for z in zl:
        kinds[z['kind']] = kinds.get(z['kind'], 0) + 1
    nonstruct = [z for z in zl if z['kind'] in ('small', 'UNEXPLAINED')]
    summ = {
        'zeros_total': len(zl), 'kinds': kinds, 'struct_N_total': struct,
        'max_nonstruct_zero': max([z['N'] for z in nonstruct], default=None),
        'max_N_by_kind': {k: max(z['N'] for z in zl if z['kind'] == k) for k in kinds},
        'max_E_nonstruct_zero': max([z['E'] for z in nonstruct], default=None),
        'unexplained': [z for z in zl if z['kind'] == 'UNEXPLAINED'],
        'r_pos_without_admissible_pair': rpos_noadm[:50], 'n_r_pos_without_admissible_pair': len(rpos_noadm),
        'zeros_struct': [z for z in zl if z['kind'].startswith('struct')][:400],
        'zeros_nonstruct_last': nonstruct[-60:],
        'bins': [], 'by3': {},
    }
    for bi in range(nb):
        row = {}
        for k, nm in enumerate(names):
            a = acc[bi][k]
            if a[0]:
                mu = a[1] / a[0]
                sd = math.sqrt(max(a[2] / a[0] - mu * mu, 0.0))
                row[nm] = {'n': a[0], 'mean': mu, 'sd': sd, 'min': a[3], 'max': a[4], 'agg': a[5] / a[6] if a[6] else None,
                           'disp': a[7] / a[0]}
        summ['bins'].append(row)
    for k, nm in enumerate(names):
        summ['by3'][nm] = {str(m): (by3[k][m][1] / by3[k][m][0] if by3[k][m][0] else None) for m in range(3)}
    # zeros file
    with open(os.path.join(HERE, 'zeros_%s_%s_%s.txt' % (TAG, S, key)), 'w', encoding='utf-8') as fh:
        fh.write('set %s class (c,c\')=(%d,%d): all even N in [6, %d] with r(N)=0\n' % (S, c, cp, 2 * J))
        fh.write('N  I2(N)  I*(N)  G(N)  E=G*delta*  kind  pattern  [L_top]\n')
        if len(zl) > 20000:
            fh.write('(%d zeros; only the first 20000 are listed; kinds: %s)\n' % (len(zl), kinds))
        for z in zl[:20000]:
            fh.write('%d %d %d %d %.3f %s %s %s\n' % (z['N'], z['I2'], z['Is'], z['G'], z['E'], z['kind'], z['desc'],
                                                      '' if z['Ltop'] is None else 'Ltop=%d' % z['Ltop']))
    lb = summ['bins'][-1]
    log('  (c,c\')=(%d,%d): zeros %d %s (max N by kind %s); N with I*=0: %d; max non-struct zero %s (max E %s); unexplained %d; '
        'r>0 w/o admissible pair %d' % (c, cp, len(zl), kinds, summ['max_N_by_kind'], struct, summ['max_nonstruct_zero'],
                                         summ['max_E_nonstruct_zero'], len(summ['unexplained']), len(rpos_noadm)))
    for bi, row in enumerate(summ['bins']):
        log('    bin [%d,%d): ' % tuple(bins[bi]) + '  '.join('%s %.4f(sd %.3f, agg %.4f, disp %.2f)' % (
            nm, row[nm]['mean'], row[nm]['sd'], row[nm]['agg'], row[nm]['disp'])
                                                       for nm in names if nm in row))
    log('    last bin by N mod 3: ' + '  '.join('%s %s' % (nm, ' '.join('%s' % ('-' if v is None else '%.4f' % v)
                                                                       for v in summ['by3'][nm].values())) for nm in names))
    return summ


if __name__ == '__main__':
    main()
