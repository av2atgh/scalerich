"""Ising model on a recursively partitioned square lattice (periodic boundaries).

H = - sum_<ij> J_ij s_i s_j,  J_ij = 1 inside a domain, p across a domain wall.
Rules: 'sr'   random site + random axis, cut to the cell sides (cell picked ~ area)
       'angle' random site + random angle (scale-rich rule of Both et al.)
       'cell' cell picked uniformly, uniform cut, random axis
       'side' random site, side w cut with probability w/(w+h)  (stationary shapes: use for FSS)
       'grid' periodic squares (control)
The box edge is itself a wall, so T = number of cells = 1 + number of cuts.
"""
import numpy as np, numba as nb
TC0 = 2/np.log(1+np.sqrt(2))

def partition(L, T, rule='sr', seed=0, wmin=2):
    if rule == 'angle': return partition_angle(L, T, seed)
    rng = np.random.default_rng(seed)
    lab = np.zeros((L, L), np.int32)
    if rule == 'grid':
        n = int(round(T**.5)); b = L//n; assert n*b == L
        i = np.arange(L)//b
        return (i[:, None]*n + i[None, :]).astype(np.int32)
    box = [(0, L, 0, L)]; fails = 0
    while len(box) < T:
        fails += 1
        if fails > 10**6: raise RuntimeError('cannot place cut')
        if rule in ('sr', 'side'):
            x, y = rng.integers(0, L, 2); c = lab[x, y]; x0, x1, y0, y1 = box[c]
        else:
            c = rng.integers(len(box)); x0, x1, y0, y1 = box[c]
            x = rng.integers(x0, x1); y = rng.integers(y0, y1)
        n = len(box)
        # 'side': cut side w with probability w/(w+h), keeps domain shapes statistically stationary
        pw = (x1-x0)/(x1-x0+y1-y0) if rule == 'side' else .5
        if rng.random() < pw:
            if x-x0 < wmin or x1-x < wmin: continue
            box[c] = (x0, x, y0, y1); box.append((x, x1, y0, y1)); lab[x:x1, y0:y1] = n
        else:
            if y-y0 < wmin or y1-y < wmin: continue
            box[c] = (x0, x1, y0, y); box.append((x0, x1, y, y1)); lab[x0:x1, y:y1] = n
        fails = 0
    return lab

def partition_angle(L, T, seed=0, amin=4):
    """Scale-rich rule of Both et al. on the lattice: random site, uniform random angle, straight cut to the cell sides."""
    rng = np.random.default_rng(seed); lab = np.zeros((L, L), np.int32); box = [(0, L, 0, L)]
    while len(box) < T:
        x, y = rng.integers(0, L, 2); c = lab[x, y]; x0, x1, y0, y1 = box[c]; th = rng.random()*np.pi
        sub = lab[x0:x1, y0:y1]; X = np.arange(x0, x1)[:, None]-x-rng.random(); Y = np.arange(y0, y1)[None, :]-y-rng.random()
        m = sub == c; new = m & (X*np.cos(th)+Y*np.sin(th) > 0); k = new.sum()
        if k < amin or m.sum()-k < amin: continue
        n = len(box); sub[new] = n
        for q, d in ((new, n), (m & ~new, c)):
            i = np.where(q.any(1))[0]; j = np.where(q.any(0))[0]; b = (x0+i[0], x0+i[-1]+1, y0+j[0], y0+j[-1]+1)
            if d == n: box.append(b)
            else: box[c] = b
    return lab

def contacts(lab):
    """edge list (i, j, shared length) of the domain contact graph"""
    n = lab.max()+1; a = lab.ravel().astype(np.int64)
    k = []
    for ax in (0, 1):
        b = np.roll(lab, -1, ax).ravel().astype(np.int64); m = a != b
        k.append(np.minimum(a[m], b[m])*n + np.maximum(a[m], b[m]))
    k, c = np.unique(np.concatenate(k), return_counts=True)
    return (k//n).astype(np.int32), (k % n).astype(np.int32), c.astype(float)

def bonds(lab):
    """neighbour list as (i, j, is_wall); box edge counts as wall"""
    L = lab.shape[0]; idx = np.arange(L*L).reshape(L, L)
    I, J, W = [], [], []
    for ax in (0, 1):
        w = lab != np.roll(lab, -1, ax)
        if ax == 0: w[-1, :] = True
        else: w[:, -1] = True
        I.append(idx.ravel()); J.append(np.roll(idx, -1, ax).ravel()); W.append(w.ravel())
    return (np.concatenate(I).astype(np.int32), np.concatenate(J).astype(np.int32), np.concatenate(W))

@nb.njit(cache=True)
def _find(par, i):
    while par[i] != i:
        par[i] = par[par[i]]; i = par[i]
    return i

@nb.njit(cache=True, fastmath=True)
def sw(n, I, J, Jb, beta, cell, ncell, s, nth, nms, seed):
    """Swendsen-Wang on any ferromagnetic graph. Returns means of
    e, e^2, m2, m4 (cluster estimators), q = sum_c a_c (M_c/a_c)^2 / n, |m|"""
    np.random.seed(seed)
    P = 1-np.exp(-2*beta*Jb); par = np.empty(n, np.int32); size = np.empty(n)
    area = np.zeros(ncell)
    for i in range(n): area[cell[i]] += 1
    out = np.zeros(6); Mc = np.empty(ncell); flip = np.empty(n, np.int8)
    for t in range(nth+nms):
        for i in range(n): par[i] = i; size[i] = 0; flip[i] = 1 if np.random.random() < .5 else -1
        for b in range(len(I)):
            i = I[b]; j = J[b]
            if s[i] == s[j] and np.random.random() < P[b]:
                ri = _find(par, i); rj = _find(par, j)
                if ri != rj:
                    if ri < rj: par[rj] = ri
                    else: par[ri] = rj
        for i in range(n):
            r = _find(par, i); size[r] += 1; s[i] = flip[r]
        if t < nth: continue
        s2 = 0.; s4 = 0.
        for i in range(n):
            x = size[i]/n
            if x > 0: s2 += x*x; s4 += x**4
        e = 0.
        for b in range(len(I)): e -= Jb[b]*s[I[b]]*s[J[b]]
        Mc[:] = 0; M = 0.
        for i in range(n): Mc[cell[i]] += s[i]; M += s[i]
        q = 0.
        for c in range(ncell): q += Mc[c]**2/area[c]
        out += np.array([e/n, (e/n)**2, s2, 3*s2*s2-2*s4, q/n, abs(M)/n])
    return out/nms

def m1sq(T):
    """square of the exact free-edge magnetisation of the 2D Ising model (McCoy & Wu)"""
    T = np.asarray(T, float); K = 1/T
    return np.where(T < TC0, (np.cosh(2*K)-1/np.tanh(2*K))/(np.cosh(2*K)-1), 0.)
