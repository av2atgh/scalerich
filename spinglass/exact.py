"""Exact free energies of the 2D cell glass at T>0 (p<0 or random signs), on the cylinder of cells.py, along the tree of cuts (method of ../ising/treetm.py).
Domain walls are counted relative to the exact ground state (matching), separately for periodic and antiperiodic coupling around the cylinder, so that the
weights stay moderate at low T. dF = F_P - F_AP. T in units of |p| J m1^2 per unit wall length (mean cell area 1)."""
import os, ctypes, subprocess, numpy as np
from cells import System
def tree(R, seed):
    """cells.partition ('side') with its tree: same random numbers. leaf[b] = cell number or -1"""
    g = np.random.default_rng(seed); box = [(0., float(R), 0., float(R))]; cut = [None]; leaf = [-1]; st = [(0, 1.)]; n = 0
    while st:
        b, t = st.pop(); x0, x1, y0, y1 = box[b]; w, h = x1-x0, y1-y0; t -= g.exponential(1/(w*h))
        if t < 0: leaf[b] = n; n += 1; continue
        u = g.random(); a = len(box)
        if g.random() < w/(w+h): c = x0+u*w; box += [(x0, c, y0, y1), (c, x1, y0, y1)]; cut[b] = (0, c, a, a+1)
        else: c = y0+u*h; box += [(x0, x1, y0, c), (x0, x1, c, y1)]; cut[b] = (1, c, a, a+1)
        cut += [None]*2; leaf += [-1]*2; st += [(a, t), (a+1, t)]
    return box, cut, leaf
def _lib():
    d = os.path.dirname(os.path.abspath(__file__)); so = d+'/ddjoin.so'
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(d+'/ddjoin.c'): subprocess.check_call(['cc', '-O3', '-ffp-contract=off', '-shared', '-fPIC', '-o', so, d+'/ddjoin.c', '-lm'])
    L = ctypes.CDLL(so); D = np.ctypeslib.ndpointer(np.float64, flags='C'); N = np.ctypeslib.ndpointer(np.int64, flags='C'); I = ctypes.c_long
    L.joindd.argtypes = [I, I, N, N, N, N, D, D, I, D, D, I, D, D, D, D]; L.joindd.restype = ctypes.c_double; L.closedd.argtypes = [I, D, D, D, D]; L.closedd.restype = ctypes.c_double; return L
LIB = _lib()
def join(S1, S2, e1, x1, e2, x2, pos, cum, beta, perm):
    """as treetm.join, one temperature; S = (hi, lo); cum = running signed coupling along the cut: weight between two ends exp(-2 beta (cum_hi-cum_lo))"""
    n1, n2, p, q = len(e1), len(e2), len(x1), len(x2); nE = n1+n2+2; n = nE+2*(p+q); A0 = 1+n1+2*p; P = np.arange(p); Q = np.arange(q); w = lambda a, b: np.stack([a, b], 1).ravel()
    lp = np.concatenate([[0], 1+np.arange(n1), [A0], A0+1+2*q+np.arange(n2), w(1+n1+P, n1+2*p-P), w(A0+1+Q, A0+2*q-Q)])
    src = np.concatenate([[0], np.full(n1, 1), [0], np.full(n2, 2), w(0*P+1, 0*P), w(0*Q, 0*Q+2)])
    idx = np.concatenate([[0], e1, [p+1], e2, w(x1, p-P), w(p+2+Q, x2[::-1])])
    c = lambda a: np.ascontiguousarray(a, np.int64); h = np.empty((nE, nE)); l = np.empty((nE, nE))
    lz = LIB.joindd(n, nE, c(lp), c(src), c(idx), c(perm), pos, np.exp(-2*beta*(cum-(cum.max()+cum.min())/2)), len(S1[0]), *S1, len(S2[0]), *S2, h, l)
    return (h, l), lz
def tree2(R, seed, rule):
    """cells.partition2 or partition('random') with its tree"""
    g = np.random.default_rng(seed); box = [(0., float(R), 0., float(R))]; cut = [None]; leaf = [-1]; n = 0
    def split(b, axr, u, r):
        x0, x1, y0, y1 = box[b]; w, h = x1-x0, y1-y0; a = len(box)
        if r < (.5 if axr else w/(w+h)): z = x0+u*w; box.extend([(x0, z, y0, y1), (z, x1, y0, y1)]); cut[b] = (0, z, a, a+1)
        else: z = y0+u*h; box.extend([(x0, x1, y0, z), (x0, x1, z, y1)]); cut[b] = (1, z, a, a+1)
        cut.extend([None]*2); leaf.extend([-1]*2); return a, a+1
    if rule[:4] == 'cell':
        st = [0]
        while len(st) < R*R: i = g.integers(len(st)); u = g.random(); st[i], b = split(st[i], rule == 'cellrandom', u, g.random()); st.append(b)
        for i, b in enumerate(st): leaf[b] = i
        return box, cut, leaf
    q = float(rule[6:]) if rule[:6] == 'frozen' else None; st = [(0, 1.)]
    while st:
        b, t = st.pop(); c = box[b]; t -= g.exponential(1/((c[1]-c[0])*(c[3]-c[2])))
        if t < 0: leaf[b] = n; n += 1; continue
        u = g.random()
        for d in split(b, q is None, u, g.random()):
            if q is not None and g.random() < q: leaf[d] = n; n += 1
            else: st.append((d, t))
    return box, cut, leaf
class Glass:
    def __init__(s, R, seed, sign='af', rule='side'):
        s.R = R; s.S = S = System(R, seed, rule, sign); s.box, s.cut, leaf = tree(R, seed) if rule == 'side' else tree2(R, seed, rule)
        assert np.allclose(np.array([s.box[b] for b in np.argsort(np.where(np.array(leaf) < 0, 10**9, leaf))[:S.n]]), S.box)
        from cells import walls; W = walls(S.box, R); nbr = [[] for _ in range(S.n)]
        for e, w in enumerate(W):
            if not S.seam[e]: nbr[w[0]].append((w[1], e)); nbr[w[1]].append((w[0], e))
        s.line = {}
        for e, w in enumerate(W):
            ax = 0 if w[3][0] == w[4][0] and w[3][1] != w[4][1] else 1; lo, hi = (w[3][1], w[4][1]) if ax == 0 else (w[3][0], w[4][0])
            if ax == 1 and hi <= lo: hi = float(R)            # x=R was mapped to 0
            s.line.setdefault((ax, w[3][ax]), []).append((lo, hi, e))
        for k in s.line: s.line[k].sort()
        s.st = {}                                               # bc (+1 periodic, -1 antiperiodic): energy, satisfied (+1/-1) per wall
        for t in (0, 1):
            f = S.ground(t)[1]; q = np.where(f, -1, 1)          # q=1: satisfied
            sp = np.zeros(S.n, int); sp[0] = 1; todo = [0]
            while todo:
                i = todo.pop()
                for j, e in nbr[i]:
                    v = -S.sg[e]*q[e]*sp[i]
                    if sp[j] == 0: sp[j] = v; todo.append(j)
                    else: assert sp[j] == v
            bc = {int(-S.sg[e]*q[e]*sp[W[e][0]]*sp[W[e][1]]) for e in np.where(S.seam)[0]}; assert len(bc) == 1
            s.st[bc.pop()] = (-(S.w*q).sum(), q)
        assert len(s.st) == 2
    def cums(s, q, ax, c):
        L = s.line[ax, c]; y = [L[0][0]]; v = [0.]
        for lo, hi, e in L: y.append(hi); v.append(v[-1]+q[e]*s.S.w[e])
        return dict(zip(y, v))
    def lnz(s, bc, beta): return np.array([s._lnz(bc, float(b)) for b in np.atleast_1d(beta)])
    def _lnz(s, bc, beta):
        """ln(Z/2) + beta*E_ground for boundary condition bc; >= 0"""
        q = s.st[bc][1]; box, cut = s.box, s.cut; lz = 0.; st = [None]*len(box); e0 = (([], [], [], []), (np.zeros((0, 0)),)*2); s.big = 0.
        for b in range(len(box)-1, -1, -1):
            if cut[b] is None: st[b] = e0; continue
            ax, c, a1, a2 = cut[b]; (s1, S1), (s2, S2) = st[a1], st[a2]; st[a1] = st[a2] = None; x0, x1, y0, y1 = box[b]
            o1 = np.cumsum([0]+[len(z) for z in s1]); o2 = np.cumsum([0]+[len(z) for z in s2]); r = lambda o, i: np.arange(o[i], o[i+1])
            if ax == 0: E1, X1, E2, X2, B, Aa = (2, 3, 0), 1, (0, 1, 2), 3, y1, y0
            else: E1, X1, E2, X2, B, Aa = (3, 0, 1), 2, (1, 2, 3), 0, x0, x1
            pos = [B, *s1[X1][::-1], Aa, *s2[X2][::-1]]; C = s.cums(q, ax, c); cum = np.array([C[z] for z in pos]); at = {}; j = 1
            for i in E1: at[1, i] = np.arange(j, j+len(s1[i])); j += len(s1[i])
            eA = j; j += 1
            for i in E2: at[2, i] = np.arange(j, j+len(s2[i])); j += len(s2[i])
            if ax == 0: sides = (s1[0]+[c]+s2[0], s2[1], s2[2]+[c]+s1[2], s1[3]); perm = [at[1, 0], [eA], at[2, 0], at[2, 1], at[2, 2], [0], at[1, 2], at[1, 3]]
            else: sides = (s1[0], s1[1]+[c]+s2[1], s2[2], s2[3]+[c]+s1[3]); perm = [at[1, 0], at[1, 1], [eA], at[2, 1], at[2, 2], at[2, 3], [0], at[1, 3]]
            T, d = join(S1, S2, np.concatenate([r(o1, i) for i in E1]), r(o1, X1), np.concatenate([r(o2, i) for i in E2]), r(o2, X2), np.array(pos, float), cum, beta, np.concatenate(perm).astype(np.int64))
            lz += d; st[b] = (sides, T); s.big = max(s.big, T[0].max())
        # close the cylinder: seam = one more line, its ends and all wall ends at the open top and bottom are free
        sides, T = st[0]; R = float(s.R); C = s.cums(q, 0, 0.); y = np.array([0.]*len(sides[0])+sides[1]+[R]*len(sides[2])+sides[3]); c = np.array([C[z] for z in y])
        return lz+(LIB.closedd(len(y), y, np.exp(-2*beta*(c-(c.max()+c.min())/2)), *T) if len(y) else 0.)
    def dF(s, T):
        """F_P-F_AP at temperatures T, and dE = ground-state value"""
        T = np.asarray(T, float); return s.st[1][0]-s.st[-1][0]-T*(s.lnz(1, 1/T)-s.lnz(-1, 1/T)), s.st[1][0]-s.st[-1][0]
def mirror(G):
    """the same system upside down: exact results equal, rounding errors independent"""
    import copy
    M = copy.copy(G); R = float(G.R); M.box = [(a, b, R-d, R-c) for a, b, c, d in G.box]; M.cut = [c and (c if c[0] == 0 else (1, R-c[1], c[3], c[2])) for c in G.cut]; M.line = {}
    for (ax, c), L in G.line.items(): M.line[ax, c if ax == 0 else R-c] = sorted((R-hi, R-lo, e) for lo, hi, e in L) if ax == 0 else L
    return M
