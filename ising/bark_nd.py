"""T=0 extremal reversal on L^d (d=2,3), indexed heap (one entry per spin). J[a][i]: bond from i to its +a neighbour (periodic), as wall flag."""
import numpy as np, numba as nb
from bark_power import jumps

@nb.njit(cache=True)
def part3(L, T, seed, wmin):
    """area(volume)-weighted recursive partition of the cube, axis chosen with probability proportional to the side"""
    np.random.seed(seed); lab = np.zeros((L, L, L), np.int32); B = np.zeros((T, 3, 2), np.int32); B[0, :, 1] = L; n = 1
    while n < T:
        c = lab[np.random.randint(L), np.random.randint(L), np.random.randint(L)]; s = B[c, :, 1]-B[c, :, 0]
        u = np.random.random()*s.sum(); a = 0
        while u >= s[a]: u -= s[a]; a += 1
        if s[a] < 2*wmin: continue
        x = B[c, a, 0]+np.random.randint(wmin, s[a]-wmin+1)
        B[n] = B[c]; B[n, a, 0] = x; B[c, a, 1] = x
        lab[B[n,0,0]:B[n,0,1], B[n,1,0]:B[n,1,1], B[n,2,0]:B[n,2,1]] = n; n += 1
    return lab

def walls(lab):
    """box edges are also walls, as in the 2D code"""
    d = lab.ndim; W = np.empty((d, lab.size), np.bool_)
    for a in range(d):
        w = lab != np.roll(lab, -1, a); i = [slice(None)]*d; i[a] = -1; w[tuple(i)] = True; W[a] = w.ravel()
    return W

@nb.njit(cache=True)
def order(L, d, W, p, h):
    n = L**d; s = np.zeros(n, np.bool_); f = np.empty(n, np.float32); st = np.array([L**(d-1-a) for a in range(d)])
    for i in range(n):
        q = 0.
        for a in range(d):
            x = (i//st[a]) % L; j = i-st[a] if x > 0 else i+(L-1)*st[a]
            q += (p if W[a, i] else 1.)+(p if W[a, j] else 1.)
        f[i] = q-h[i]
    H = np.argsort(f).astype(np.int32); P = np.empty(n, np.int32)
    for k in range(n): P[H[k]] = k
    req = np.empty(n, np.float32); seq = np.empty(n, np.int32); m = n
    for t in range(n):
        i = H[0]; req[t] = f[i]; seq[t] = i; s[i] = True; m -= 1
        if m > 0:
            z = H[m]; k = 0
            while True:
                c = 2*k+1
                if c >= m: break
                if c+1 < m and f[H[c+1]] < f[H[c]]: c += 1
                if f[H[c]] >= f[z]: break
                H[k] = H[c]; P[H[k]] = k; k = c
            H[k] = z; P[z] = k
        for a in range(d):
            x = (i//st[a]) % L
            for g in range(2):
                if g == 0: j = i+st[a] if x < L-1 else i-(L-1)*st[a]; J = p if W[a, i] else 1.
                else: j = i-st[a] if x > 0 else i+(L-1)*st[a]; J = p if W[a, j] else 1.
                if s[j] or J == 0: continue
                f[j] -= 2*J; k = P[j]
                while k > 0 and f[H[(k-1)//2]] > f[j]: H[k] = H[(k-1)//2]; P[H[k]] = k; k = (k-1)//2
                H[k] = j; P[j] = k
    return req, seq

@nb.njit(cache=True)
def part2(L, T, seed, wmin):
    np.random.seed(seed); lab = np.zeros((L, L), np.int32); B = np.zeros((T, 2, 2), np.int32); B[0, :, 1] = L; n = 1
    while n < T:
        c = lab[np.random.randint(L), np.random.randint(L)]; s = B[c, :, 1]-B[c, :, 0]; a = 0 if np.random.random()*s.sum() < s[0] else 1
        if s[a] < 2*wmin: continue
        x = B[c, a, 0]+np.random.randint(wmin, s[a]-wmin+1); B[n] = B[c]; B[n, a, 0] = x; B[c, a, 1] = x
        lab[B[n,0,0]:B[n,0,1], B[n,1,0]:B[n,1,1]] = n; n += 1
    return lab

def front(L, d, seq, frac=.5):
    """box counts of the external wall of the largest reversed cluster"""
    from scipy import ndimage as nd
    r = np.zeros(L**d, bool); r[seq[:int(frac*L**d)]] = 1; r = r.reshape((L,)*d)
    big = lambda m: (lambda l: l == np.bincount(l.ravel())[1:].argmax()+1)(nd.label(m)[0])
    A = big(r); w = A & nd.binary_dilation(big(~A)); o = []; b = 1
    while b <= L//4:
        o.append(int(w.reshape(sum(((L//b, b) for _ in range(d)), ())).any(tuple(range(1, 2*d, 2))).sum())); b *= 2
    return o, float(A.sum()/r.sum())
