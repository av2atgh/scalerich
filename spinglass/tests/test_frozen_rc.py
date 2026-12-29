"""r_s against a direct search: block the cells with u < r explicitly and look for a path; and r_s = 0 iff frozen_geom.one connects"""
import sys, numpy as np; sys.path.insert(0, '.')
from frozen_rc import *
from frozen_geom import one as geo
bad = N = 0
for q in (0., .03, .1, .2):
    for k in range(150):
        r = one(12, q, k)
        if r < 0: continue
        B, C, fr, _ = leaves(12., q, k, 10000); n = len(B); I, J, W = contacts(B, C); u = np.where(fr, 0., np.random.default_rng([k, 7]).random(n))
        def conn(x):
            ok = u <= x; adj = [[] for _ in range(n)]
            for i, j in zip(I, J): adj[i].append(j); adj[j].append(i)
            st = [i for i in range(n) if ok[i] and C[i, 2] == 1]; seen = set(st)
            while st:
                i = st.pop()
                if C[i, 3] == 2: return True
                for j in adj[i]:
                    if ok[j] and j not in seen: seen.add(j); st.append(j)
            return False
        N += 1; bad += not conn(r) or (r > 0 and conn(r-1e-12)) or ((r == 0) != (geo(12, q, k)[1] > 0))
print('cases', N, 'failures', bad); assert bad == 0
