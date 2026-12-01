"""Analytic continuation of the offset series of the packing (geometry as in dipole.py).
A(s) = sum_{n>=2} a_n n^-s, a_n = psi(n) - psi(2^k)  (k = floor log2 n)
     = G(s) + Hk(s) - zeta'(s) - ln2 [ 2^{1-s}/((s-1)(1-2^{1-s})) + 2^{-s}/(2(1-2^{-s})) + sum_k R(s,2^k) ]
  G = sum_{n>=2} (psi(n) - log n) n^-s,  Hk = sum_k (k ln2 - psi(2^k)) S_k(s),  S_k = zeta(s,2^k) - zeta(s,2^{k+1}),
  R(s,a) = zeta(s,a) - a^{1-s}/(s-1) - a^{-s}/2.   Valid for Re s > 0 away from the poles 1 + 2 pi i m/ln2, 2 pi i m/ln2.
B(s) = sum b_n n^-s, b_n = 1 - 2^{1-k}:  B = zeta(s) - 1 - 2 sum_k 2^-k S_k(s)   (Re s > 0)."""
import mpmath as mp
mp.mp.dps = 25
LN2 = mp.log(2); KMAX = 90; N0 = 2000
BERN = [mp.bernoulli(2*j)/mp.factorial(2*j) for j in range(1, 9)]
def Rasym(s, a):
    """zeta(s,a) - a^{1-s}/(s-1) - a^{-s}/2 by Euler-Maclaurin, a >= 2^10 (error ~ a^{-s-17})."""
    tot = 0; poch = s
    for j, c in enumerate(BERN, start=1):
        tot += c*poch*mp.power(a, -s-2*j+1); poch *= (s+2*j-1)*(s+2*j)
    return tot
def Z(s, k):
    a = mp.mpf(2)**k
    if k < 10: return mp.zeta(s, a)
    return mp.power(a, 1-s)/(s-1) + mp.power(a, -s)/2 + Rasym(s, a)
def S(s, k): return Z(s, k) - Z(s, k + 1)
def G(s):
    tot = mp.fsum((mp.digamma(n) - mp.log(n)) * mp.power(n, -s) for n in range(2, N0))
    # psi(n) - log n = -1/(2n) - 1/(12n^2) + 1/(120n^4) - 1/(252n^6) + 1/(240n^8) - ...
    for c, j in ((-mp.mpf(1)/2, 1), (-mp.mpf(1)/12, 2), (mp.mpf(1)/120, 4), (-mp.mpf(1)/252, 6), (mp.mpf(1)/240, 8)):
        tot += c * mp.zeta(s + j, N0)
    return tot
def Hk(s): return mp.fsum((k * LN2 - mp.digamma(2**k)) * S(s, k) for k in range(1, KMAX))
def Rsum(s):
    return mp.fsum((mp.zeta(s, 2**k) - mp.power(2**k, 1 - s)/(s - 1) - mp.power(2**k, -s)/2) if k < 10 else Rasym(s, mp.mpf(2)**k) for k in range(1, KMAX))
def A(s):
    return (G(s) + Hk(s) - mp.zeta(s, derivative=1)
            - LN2 * (mp.power(2, 1 - s)/((s - 1)*(1 - mp.power(2, 1 - s))) + mp.power(2, -s)/(2*(1 - mp.power(2, -s))) + Rsum(s)))
def B(s): return mp.zeta(s) - 1 - 2 * mp.fsum(mp.power(2, -k) * S(s, k) for k in range(1, KMAX))
if __name__ == "__main__":
    import numpy as np
    X = 2**21; n = np.arange(2, X); k = np.floor(np.log2(n)).astype(int)
    from scipy.special import digamma
    a = digamma(n) - digamma(2.0**k); b = 1 - 2.0**(1 - k)
    for s in (2.0, 1.5, 3.0):
        # direct partial sums + tail estimate (a_n ~ log(n/2^k) has mean 1-... ; use only s >= 2 for a clean check)
        print("s=%.1f  A cont %.10f  direct %.10f   B cont %.10f  direct %.10f" %
              (s, A(mp.mpf(s)), np.sum(a * n**-s), B(mp.mpf(s)), np.sum(b * n**-s)))
