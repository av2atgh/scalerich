"""contacts, live area exponent and duality of frozen_geom.py against cells.walls and a direct search for live loops"""
import sys, numpy as np; sys.path.insert(0, '.')
from cells import walls
from frozen_geom import *
def loop(n, I, J, ok, B, R):
    """live loop around the cylinder: weighted union-find replaced by BFS on the double cover coordinate"""
    adj = {}
    for i, j in zip(I, J):
        if ok[i] and ok[j]:
            s = int(B[i, 1] == R and B[j, 0] == 0 and (min(B[i,3],B[j,3]) > max(B[i,2],B[j,2]))) ; adj.setdefault(i, []).append((j, s)); adj.setdefault(j, []).append((i, -s))
    h = {}
    for r in adj:
        if r in h: continue
        h[r] = 0; st = [r]
        while st:
            a = st.pop()
            for b, s in adj[a]:
                if b not in h: h[b] = h[a]+s; st.append(b)
                elif h[b] != h[a]+s: return True
    return False
bad = [0, 0]; N = 0; cnt = [0, 0]
for q in (.02, .1, .2, .3):
    for k in range(150):
        R = 10; B, C, fr, nc = leaves(float(R), q, k, 100000); I, J, W = contacts(B, C)
        A = sorted((min(i, j), max(i, j), round(w, 9)) for i, j, w in zip(I, J, W)); D = sorted((min(x[0], x[1]), max(x[0], x[1]), round(x[2], 9)) for x in walls(B, R)); bad[0] += A != D
        r = one(R, q, k); N += 1
        l = loop(len(B), I, J, ~fr, B, R) or any((not fr[i]) and i == j for i, j in zip(I, J)); bad[1] += l == (r[1] > 0); cnt[int(l)] += 1
print('cases', N, 'contact mismatches', bad[0], 'duality failures', bad[1], 'loops no/yes', cnt); assert bad == [0, 0]
