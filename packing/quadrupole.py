"""Second moment I_yy = signed integral of y^2 over the dark phase, resolution 1/x.
Corner recursion: y_w = b_n + y_w'/n  =>  c_yy(N) = -sum_{n|N}[b_n^2 mu(N/n) + 2 b_n c_y(N/n)/n + c_yy(N/n)/n^2].
Square of side l, corner height c: int y^2 = l^2 (c^2 + c l + l^2/3). Tail I(inf)-I(x): expected x^{-3/2} Riemann (positions dominate)."""
import numpy as np, json
X = 10**6
n = np.arange(X + 1, dtype=float); inv = np.zeros(X + 1); inv[1:] = 1/n[1:]
k = np.zeros(X + 1, dtype=int); k[1:] = np.floor(np.log2(np.arange(1, X + 1)) + 1e-12).astype(int)
b = np.zeros(X + 1); b[2:] = 1 - 2.0**(1 - k[2:])
cy = np.zeros(X + 1); cyy = np.zeros(X + 1); sg = np.zeros(X + 1); sg[1] = 1
for m in range(1, X//2 + 1):
    nn = np.arange(2, X//m + 1)
    cyy[m*nn] -= b[nn]**2*sg[m] + 2*b[nn]*cy[m]/nn + cyy[m]/nn**2
    cy[m*nn] -= b[nn]*sg[m] + cy[m]/nn
    sg[m*nn] -= sg[m]
term = inv**2*(cyy + cy*inv + sg*inv**2/3)
I = np.cumsum(term)
# limit: extrapolate with the tail law (tail is O(x^-3/2)); use I at X plus nothing, then check spectrum of I(X)-I(x) ~ tail - tail(X)
lx = np.linspace(np.log(1e3), np.log(X/30), 60000); xs = np.exp(lx).astype(int)
y = (I[-1] - I[xs])*xs**1.5
q = np.array_split(y, 6); rms = [float(np.sqrt(np.mean(t**2))) for t in q]
win = np.hanning(len(lx)); om = np.arange(5, 45, 0.02)
P = np.abs(np.array([np.sum((y - y.mean())*win*np.exp(-1j*o*lx)) for o in om]))
pk = [round(float(om[i]), 2) for i in range(1, len(om)-1) if P[i] > P[i-1] and P[i] > P[i+1] and P[i] > 0.12*P.max()]
print("I_yy(X) =", I[-1], " tail*x^1.5 rms", np.round(rms, 3), "\npeaks", pk)
json.dump(dict(Iyy=float(I[-1]), rms=rms, peaks=pk), open("results/quadrupole.json", "w"), indent=1)
