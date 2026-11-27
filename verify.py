#!/usr/bin/env python3
"""Independent exact verifier for ternary Legendre pairs (KLW, arXiv:2611.31067, eq. (1)).
Usage: verify.py A B   (exponent words, digit r = omega^r, omega = exp(2 pi i/3))
Written separately from the C search code; uses exact arithmetic in Z[omega] via Python Fractions-free integer
pairs (u, v) = u + v*omega, with omega^2 = -1 - omega, and conj(omega) = omega^2. Also a float cross-check."""
import sys, cmath
def mul(p, q):   # (a+b w)(c+d w) = ac + (ad+bc) w + bd w^2 = (ac-bd) + (ad+bc-bd) w
    a, b = p; c, d = q
    return (a*c - b*d, a*d + b*c - b*d)
def conj(p):     # conj(a + b w) = a + b w^2 = (a-b) - b w
    a, b = p
    return (a - b, -b)
W = {0: (1, 0), 1: (0, 1), 2: (-1, -1)}
def paf(X, s):
    n = len(X); u = v = 0
    for j in range(n):
        t = mul(X[j], conj(X[(j + s) % n])); u += t[0]; v += t[1]
    return (u, v)
def check(Aw, Bw, verbose=True):
    ok = True
    if len(Aw) != len(Bw) or set(Aw + Bw) - set("012"):
        return False
    l = len(Aw); A = [W[int(c)] for c in Aw]; B = [W[int(c)] for c in Bw]
    for s in range(1, l):
        pa, pb = paf(A, s), paf(B, s)
        if (pa[0] + pb[0], pa[1] + pb[1]) != (-2, 0):
            ok = False
            if verbose: print(f"lag {s}: PAF_A={pa} PAF_B={pb} sum != -2")
    # float cross-check
    w = cmath.exp(2j * cmath.pi / 3); Af = [w ** int(c) for c in Aw]; Bf = [w ** int(c) for c in Bw]
    err = max(abs(sum(Af[j] * Af[(j + s) % l].conjugate() + Bf[j] * Bf[(j + s) % l].conjugate() for j in range(l)) + 2)
              for s in range(1, l))
    if verbose:
        print(f"length {l}; composition A {[Aw.count(c) for c in '012']} B {[Bw.count(c) for c in '012']}; "
              f"exact: {'PASS' if ok else 'FAIL'}; float max|PAF_A+PAF_B+2| = {err:.2e}")
    return ok and err < 1e-9
if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "selftest":
        assert check("12021", "12021") and check("00120202121121", "00112211022201")
        assert check("00111100112022022122102021110120202", "00011100121002021221102122210120122")
        assert not check("00120202121121", "00112211022210", verbose=False)
        print("selftest ok")
    else:
        sys.exit(0 if check(sys.argv[1], sys.argv[2]) else 1)
