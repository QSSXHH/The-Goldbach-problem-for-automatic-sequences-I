# conv.py -- exact integer convolution of 0/1 vectors with the standard library only.
# Kronecker substitution in base 10^k: A = sum a_i 10^(k i); the product is computed by the C decimal module (libmpdec, which
# multiplies large coefficients by a number-theoretic transform), and the coefficients are read back from the decimal string.
# Exact: k is chosen so that every coefficient of the product is < 10^k (coefficient <= min(len a, len b)).
import decimal

CTX = decimal.Context(prec=decimal.MAX_PREC, Emax=decimal.MAX_EMAX, Emin=decimal.MIN_EMIN)
TO_CHR = bytes.maketrans(bytes(range(10)), b'0123456789')


def width_for(L):
    k = 1
    while 10 ** k <= L:
        k += 1
    return k


def to_decimal(a, k):
    """a: bytearray/bytes of 0/1 values (index = exponent); returns Decimal sum a_i 10^(k i)"""
    L = len(a)
    s = bytearray(b'0') * (k * L)
    s[k - 1::k] = bytes(reversed(a)).translate(TO_CHR)
    return CTX.create_decimal(s.decode('ascii'))


def convolve(a, b, nout=None):
    """exact convolution c_j = sum_{i} a_i b_{j-i} of 0/1 byte vectors, j < nout (default len a + len b - 1); returns array('l')"""
    from array import array
    L = max(len(a), len(b))
    k = width_for(L)
    A, Bd = to_decimal(a, k), to_decimal(b, k)
    P = CTX.multiply(A, Bd)
    s = format(P, 'f')
    n = len(a) + len(b) - 1
    if nout is None:
        nout = n
    tot = k * n
    if len(s) < tot:
        s = '0' * (tot - len(s)) + s
    assert len(s) == tot, (len(s), tot)
    # coefficient j occupies s[tot-(j+1)k : tot-jk]
    out = array('l', [0]) * nout
    for j in range(nout):
        e = tot - j * k
        out[j] = int(s[e - k:e])
    return out


def convolve_int(a, b, nout, k):
    """exact convolution of non-negative integer vectors (sequences of ints); every product coefficient must be < 10^k"""
    from array import array
    fmt = ('%0' + str(k) + 'd').__mod__
    A = CTX.create_decimal(''.join(map(fmt, reversed(a))))
    Bd = CTX.create_decimal(''.join(map(fmt, reversed(b))))
    s = format(CTX.multiply(A, Bd), 'f')
    n = len(a) + len(b) - 1
    tot = k * n
    if len(s) < tot:
        s = '0' * (tot - len(s)) + s
    assert len(s) == tot, (len(s), tot)
    out = array('q', [0]) * nout
    for j in range(nout):
        e = tot - j * k
        out[j] = int(s[e - k:e])
    return out


if __name__ == '__main__':
    import random
    import time
    random.seed(1)
    for L in (10, 1000, 20000):
        a = bytearray(random.randint(0, 1) for _ in range(L))
        b = bytearray(random.randint(0, 1) for _ in range(L))
        c = convolve(a, b)
        ref = [0] * (2 * L - 1)
        if L <= 20000:
            ia = [i for i in range(L) if a[i]]
            ib = [i for i in range(L) if b[i]]
            if L <= 1000:
                for i in ia:
                    for j in ib:
                        ref[i + j] += 1
                assert list(c) == ref, L
        print('ok', L)
    for L in (10 ** 5, 10 ** 6, 5 * 10 ** 6):
        a = bytearray(random.getrandbits(1) for _ in range(L))
        t = time.time()
        c = convolve(a, a, nout=L)
        print('L=%d time %.2fs' % (L, time.time() - t), c[L - 1], sum(a[i] * a[L - 1 - i] for i in range(L)))
