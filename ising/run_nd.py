"""run_nd.py d L samples a p/s,p/s,... [first seed]: thresholds and jump sizes; results/nd_d{d}_L{L}_a{a}_{ps}.npz"""
import sys, os, time
from bark_nd import *
d, L, ns, a = map(int, sys.argv[1:5]); sg = .3; K = [0, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5]; s0 = int(sys.argv[6]) if len(sys.argv) > 6 else 0; t0 = time.time()
for ps in map(float, sys.argv[5].split(',')):
    o = {}; M = []; F = []; C = []
    for sd in range(s0, s0+ns):
        lab = (part2 if d == 2 else part3)(L, L**d//a, sd, 2); h = np.random.default_rng(sd+99).normal(0, sg, L**d).astype(np.float32)
        r, q = order(L, d, walls(lab), ps*sg, h); S = jumps(r, 0, 0, 1); M.append(S.max()/L**d)
        for k in K: S = jumps(r, k); o[f'{k:.0e}_{sd}'] = S[S >= 16].astype(np.int32)
        f, c = front(L, d, q); F.append(f); C.append(c)
    np.savez_compressed(f'results/nd_d{d}_L{L}_a{a}_{ps}_{s0}.npz', smax=M, front=F, share=C, seeds=np.arange(s0, s0+ns), **o)
    D = -np.diff(np.log2(np.array(F)), axis=1).mean(0)
    print(d, L, a, ps, 'smax/N %.4f(%.4f)' % (np.mean(M), np.std(M)/ns**.5), 'D', D.round(2), 'share %.2f' % np.mean(C), round(time.time()-t0), 's', flush=True)
