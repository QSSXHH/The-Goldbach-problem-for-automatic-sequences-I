# digits.py -- digit functions on [0, X) as bytearrays (values 0..m-1), built by block recursions at C speed, with
# brute-force checks.  Standard library only.
from math import gcd, isqrt

FLIP = bytes.maketrans(b'\x00\x01', b'\x01\x00')
INC3 = bytes.maketrans(b'\x00\x01\x02', b'\x01\x02\x00')


def sieve(X):
    """isp[n] = 1 iff n prime, 0 <= n < X"""
    isp = bytearray([1]) * X
    isp[0] = 0
    if X > 1:
        isp[1] = 0
    for i in range(2, isqrt(X - 1) + 1):
        if isp[i]:
            isp[i * i::i] = bytes(len(range(i * i, X, i)))
    return isp


def thue_morse(X):
    """t(n) = s_2(n) mod 2: t[2^k + m] = 1 - t[m]"""
    t = bytearray(b'\x00')
    while len(t) < X:
        t += t.translate(FLIP)
    return t[:X]


def rudin_shapiro(X):
    """r(n) = (number of blocks 11 in binary n) mod 2: r[2^k + m] = r[m] xor [m >= 2^(k-1)]"""
    r = bytearray(b'\x00\x00')
    while len(r) < X:
        h = len(r) // 2
        r += r[:h] + r[h:].translate(FLIP)
    return r[:X]


def s3_mod2(X):
    """s_3(n) mod 2: s[j 3^k + m] = s[m] + j"""
    s = bytearray(b'\x00')
    while len(s) < X:
        s = s + s.translate(FLIP) + s
    return s[:X]


def zeck_mod3(X):
    """z(n) mod 3, z = number of terms of the Zeckendorf representation: z(n) = 1 + z(n - F) on [F_k, F_{k+1})"""
    z = bytearray(b'\x00')
    a, b = 1, 2
    while len(z) < X:
        assert len(z) == a
        z += z[:b - a].translate(INC3)
        a, b = b, a + b
    return z[:X]


def missing_digit(X, base, a0):
    """1 iff no base-`base` digit of n equals a0 (a0 != 0, so leading zeros are harmless)"""
    assert a0 != 0
    d = bytearray(b'\x01')
    while len(d) < X:
        z = bytes(len(d))
        d = bytearray(b''.join(bytes(d) if j != a0 else z for j in range(base)))
    return d[:X]


def coprime_mask(X, W):
    base = bytes(1 if gcd(i, W) == 1 else 0 for i in range(W))
    return bytearray((base * (X // W + 1))[:X])


# ---------------------------------------------------------------- brute-force references
def _tm(n):
    return bin(n).count('1') & 1


def _rs(n):
    return bin(n & (n >> 1)).count('1') & 1


def _digits(n, b):
    out = []
    while n:
        out.append(n % b)
        n //= b
    return out


def _zeck(n):
    F = [1, 2]
    while F[-1] <= n:
        F.append(F[-1] + F[-2])
    c = 0
    for f in reversed(F):
        if f <= n:
            n -= f
            c += 1
    return c


def self_check(X=200000, seed=7):
    import random
    rnd = random.Random(seed)
    tm, rs, s3, zk = thue_morse(X), rudin_shapiro(X), s3_mod2(X), zeck_mod3(X)
    md1, md2 = missing_digit(X, 7, 1), missing_digit(X, 7, 2)
    isp = sieve(X)
    pts = list(range(0, 300)) + [rnd.randrange(X) for _ in range(3000)]
    for n in pts:
        assert tm[n] == _tm(n), ('tm', n)
        assert rs[n] == _rs(n), ('rs', n)
        assert s3[n] == sum(_digits(n, 3)) % 2, ('s3', n)
        assert zk[n] == _zeck(n) % 3, ('zeck', n)
        assert md1[n] == (1 not in _digits(n, 7)), ('md1', n)
        assert md2[n] == (2 not in _digits(n, 7)), ('md2', n)
        assert isp[n] == (n > 1 and all(n % p for p in range(2, isqrt(n) + 1))), ('prime', n)
    return len(pts)


if __name__ == '__main__':
    print('self check points:', self_check())
