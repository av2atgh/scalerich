"""Exact 2D Ising partition function at zero field, computed along the tree of cuts.
State of a box: S[i,j] = Z(domain wall enters at wall end i, leaves at j)/Z(no wall crosses the perimeter), i,j = ends of inner walls on the
perimeter, counterclockwise. All other boundary states are Pfaffians of S (planar, zero field), so S is the complete state.
Leaf (uniform spin): no ends. Join two sisters: the cut is a line of weight exp(-2 k d); contract the wall ends that meet on it, innermost
pair first; every pivot is >= 1 (ratio of positive sums), so no pivoting. ln Z = sum of ln pivots (relative to all spins equal).
Root: opposite edges fixed, other two free. D = ln Z(++)/Z(+-) = domain-wall free energy, in both directions."""
import numpy as np, numba as nb
from model import TC0

def tree(L, N, seed, wmin=1, rule='side'):
    """Same random numbers and same partition as model.partition for 'side'. L=0: continuum, box of side sqrt(N)."""
    rng = np.random.default_rng(seed); s = float(N)**.5; box = [(0, L or s)*2]; cut = [None]; n = 1; f = 0
    while n < N:
        f += 1; assert f < 10**6
        x, y = rng.integers(0, L, 2) if L else rng.random(2)*s
        k = 0
        while cut[k] is not None: ax, c, a, b = cut[k]; k = a if (x, y)[ax] < c else b
        x0, x1, y0, y1 = box[k]; w, h = x1-x0, y1-y0; ax = 0 if rng.random() < (w/(w+h) if rule == 'side' else .5) else 1
        c, lo, hi = ((x, x0, x1), (y, y0, y1))[ax]
        if L and (c-lo < wmin or hi-c < wmin): continue
        _split(box, cut, k, ax, c); n += 1; f = 0
    return box, cut
def _split(box, cut, k, ax, c):
    x0, x1, y0, y1 = box[k]; a = len(box); cut[k] = (ax, c, a, a+1); cut += [None]*2
    box += [(x0, c, y0, y1), (c, x1, y0, y1)] if ax == 0 else [(x0, x1, y0, c), (x0, x1, c, y1)]
def grid(n):
    """n x n unit squares, halved recursively"""
    box = [(0, n, 0, n)]; cut = [None]; halve(box, cut, 0); return box, cut
def halve(box, cut, k):
    st = [k]
    while st:
        k = st.pop(); x0, x1, y0, y1 = box[k]
        if max(x1-x0, y1-y0) > 1:
            ax = 0 if x1-x0 >= y1-y0 else 1; _split(box, cut, k, ax, (x0+x1)//2 if ax == 0 else (y0+y1)//2); st += cut[k][2:]
def full(L, N, seed, wmin=2):
    """every spin: cells cut further down to single sites. returns also wall flag per cut"""
    box, cut = tree(L, N, seed, wmin); m = len(box); wall = [c is not None for c in cut]
    for k in range(m):
        if cut[k] is None: halve(box, cut, k)
    return box, cut, np.array(wall+[False]*(len(box)-m))

@nb.njit(cache=True, fastmath=True)
def join(S1, S2, e1, x1, e2, x2, pos, k, perm):
    """S1,S2 (nk,m,m); e: outer ends, x: ends on the cut, both in the logical order; pos: positions on the cut of [end_B, x' reversed, end_A, y'];
    k: coupling per length. returns S of the parent, ln Z increment"""
    nk = len(k); n1 = len(e1); n2 = len(e2); p = len(x1); q = len(x2); nE = n1+n2+2; n = nE+2*(p+q)
    # logical order: end_B, e1, x, x'rev, end_A, y', y(rev), e2 ; storage: E in logical order, then pairs with the innermost last
    lp = np.empty(n, np.int64); src = np.empty(n, np.int64); idx = np.empty(n, np.int64); o = 0
    A0 = 1+n1+2*p; lp[0] = 0; src[0] = 0; idx[0] = 0
    for i in range(n1): lp[1+i] = 1+i; src[1+i] = 1; idx[1+i] = e1[i]
    lp[1+n1] = A0; src[1+n1] = 0; idx[1+n1] = p+1
    for i in range(n2): lp[2+n1+i] = A0+1+2*q+i; src[2+n1+i] = 2; idx[2+n1+i] = e2[i]
    o = nE
    for i in range(p):      # outermost x1 .. innermost xn
        lp[o] = 1+n1+i; src[o] = 1; idx[o] = x1[i]; lp[o+1] = n1+2*p-i; src[o+1] = 0; idx[o+1] = p-i; o += 2
    for i in range(q):      # y'1 with y_1 outermost; x2 holds ym..y1
        lp[o] = A0+1+i; src[o] = 0; idx[o] = p+2+i; lp[o+1] = A0+2*q-i; src[o+1] = 2; idx[o+1] = x2[q-1-i]; o += 2
    out = np.empty((nk, nE, nE)); lz = np.zeros(nk); A = np.empty((n, n)); u = np.empty(n); v = np.empty(n)
    for t in range(nk):
        for i in range(n):
            for j in range(i+1, n):
                a = 0.
                if src[i] == src[j]:
                    if src[i] == 0: a = np.exp(-2*k[t]*abs(pos[idx[i]]-pos[idx[j]]))
                    elif src[i] == 1: a = S1[t, idx[i], idx[j]]
                    else: a = S2[t, idx[i], idx[j]]
                A[i, j] = a if lp[i] < lp[j] else -a
        for b in range(n-1, nE, -2):
            a = b-1; pv = A[a, b]+1; lz[t] += np.log(pv)
            for i in range(a): u[i] = A[i, a]; v[i] = A[i, b]
            for i in range(a):
                c = u[i]/pv; d = v[i]/pv; r = A[i]
                for j in range(i+1, a): r[j] += d*u[j]-c*v[j]
        for i in range(nE):
            out[t, i, i] = 0.
            for j in range(i+1, nE): z = A[perm[i], perm[j]] if perm[i] < perm[j] else A[perm[j], perm[i]]; out[t, i, j] = z; out[t, j, i] = z
    return out, lz

def contract(box, cut, k):
    """k: (number of cuts' couplings) array (nk,) or (nk, n_boxes): coupling per unit length of each cut. returns ends by side, S, ln Z"""
    k = np.asarray(k, float); nk = len(k); lz = np.zeros(nk); st = [None]*len(box); empty = ([], [], [], [])
    zero = np.zeros((nk, 0, 0))
    for b in range(len(box)-1, -1, -1):          # daughters come after their mother
        if cut[b] is None: st[b] = (empty, zero); continue
        ax, c, a1, a2 = cut[b]; (s1, S1), (s2, S2) = st[a1], st[a2]; st[a1] = st[a2] = None; x0, x1, y0, y1 = box[b]
        o1 = np.cumsum([0]+[len(s) for s in s1]); o2 = np.cumsum([0]+[len(s) for s in s2]); R = lambda o, i: np.arange(o[i], o[i+1])
        # sides 0 bottom (x up), 1 right (y up), 2 top (x down), 3 left (y down)
        if ax == 0: E1, X1, E2, X2, B, Aa = (2, 3, 0), 1, (0, 1, 2), 3, y1, y0
        else: E1, X1, E2, X2, B, Aa = (3, 0, 1), 2, (1, 2, 3), 0, x0, x1
        pos = np.array([B, *s1[X1][::-1], Aa, *s2[X2][::-1]], float)
        e1 = np.concatenate([R(o1, i) for i in E1]); e2 = np.concatenate([R(o2, i) for i in E2])
        # storage index of every outer end, then order them by side for the mother
        at = {}; j = 1
        for i in E1: at[1, i] = np.arange(j, j+len(s1[i])); j += len(s1[i])
        eA = j; j += 1
        for i in E2: at[2, i] = np.arange(j, j+len(s2[i])); j += len(s2[i])
        if ax == 0:
            sides = (s1[0]+[c]+s2[0], s2[1], s2[2]+[c]+s1[2], s1[3])
            perm = np.concatenate([at[1, 0], [eA], at[2, 0], at[2, 1], at[2, 2], [0], at[1, 2], at[1, 3]])
        else:
            sides = (s1[0], s1[1]+[c]+s2[1], s2[2], s2[3]+[c]+s1[3])
            perm = np.concatenate([at[1, 0], at[1, 1], [eA], at[2, 1], at[2, 2], at[2, 3], [0], at[1, 3]])
        S, d = join(S1, S2, e1, R(o1, X1), e2, R(o2, X2), pos, k if k.ndim == 1 else k[:, b].copy(), perm.astype(np.int64)); lz += d; st[b] = (sides, S)
    return st[0][0], st[0][1], lz

def signed(S, sg):
    """ln |sum_x prod sg^x T(x)| over the ends in S"""
    m = len(sg); sgn = np.triu(np.ones((m, m)), 1); sgn = sgn-sgn.T; O = -sgn*np.outer(sg, sg)     # partner legs in reversed order
    return .5*np.linalg.slogdet(np.block([[S*sgn, np.eye(m)], [-np.eye(m), O]]))[1]
def walls(sides, S):
    """D = ln Z++/Z+- (left-right, bottom-top), and ln Z with all edges free (per coupling), relative to ln Z of contract"""
    o = np.cumsum([0]+[len(s) for s in sides]); out = np.zeros((len(S), 3))
    for t in range(len(S)):
        for d, (a, b) in enumerate(((0, 2), (1, 3))):
            i = np.r_[o[a]:o[a+1], o[b]:o[b+1]]; sg = np.r_[np.ones(len(sides[a])), -np.ones(len(sides[b]))]; Q = S[t][np.ix_(i, i)]
            r = np.exp(signed(Q, sg)-signed(Q, abs(sg))); out[t, d] = np.log((1+r)/max(1-r, 1e-300))
        out[t, 2] = signed(S[t], np.ones(o[4]))
    return out
