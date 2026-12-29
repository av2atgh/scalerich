"""growth of the domain scale with R at fixed rule: L_w = sum w^2/sum w (length-weighted wall length), L_a = sqrt(sum a^2/sum a) (area-weighted size). lambda ~ R^y.
If the glass were the ordinary 2D one (theta0) on blocks of size lambda: dE ~ lambda (R/lambda)^theta0, i.e. theta = y + theta0 (1-y)."""
import numpy as np
from multiprocessing import Pool
from cells import partition, walls
TH = dict(side=-.261, random=.053, cell=.246, cellrandom=.254)
def one(a):
    R, s, rule = a; b = partition(R, s, rule); w = np.array([x[2] for x in walls(b, R)]); A = (b[:, 1]-b[:, 0])*(b[:, 3]-b[:, 2]); return (w**2).sum()/w.sum(), ((A**2).sum()/A.sum())**.5, max((b[:, 1]-b[:, 0]).max(), (b[:, 3]-b[:, 2]).max()), A.max()**.5
if __name__ == '__main__':
    Rs = np.array([16, 24, 32, 48, 64])
    with Pool(3) as P:
        for rule in ('side', 'random', 'cell', 'cellrandom', 'frozen0.1', 'frozen0.25', 'frozen0.4'):
            M = np.array([np.mean(P.map(one, [(R, R*10**6+k, rule) for k in range(int(60000/R**1.5))]), 0) for R in Rs]); y = [np.polyfit(np.log(Rs), np.log(M[:, i]), 1)[0] for i in range(4)]
            print(f'{rule:11s} exponents y: L_w {y[0]:.2f} L_a {y[1]:.2f} longest side {y[2]:.2f} largest sqrt(area) {y[3]:.2f}'+(f' | theta seen {TH[rule]:+.2f}, ordinary glass on scale L_w {y[0]-.27*(1-y[0]):+.2f}, on L_a {y[1]-.27*(1-y[1]):+.2f}' if rule in TH else ''), '| L_w', M[:, 0].round(2), 'L_a', M[:, 1].round(2), flush=True)
