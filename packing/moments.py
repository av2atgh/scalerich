"""Small-q scattering of the +- packing = signed moments of the visible two-colour density phi = sum_S sign(S) 1_S.
phi is the indicator of the even-depth visible phase (telescoping), so F(q) = int phi e^{-iq.r} = F0 - i q.P + ...
P0(x) = sum_{N<=x} mu(N)/N^2 (area), P_x(x) = sum_{N<=x} [c_x(N)/N^2 + mu(N)/(2N^3)], same for y (side >= 1/x).
Limits: P0 = 1/zeta(2); P_i = C_i(2) + 1/(2 zeta(3)), C_i(2) = -Y(2)/(zeta(2) zeta(3)), Y = A, B.
Tails P(inf) - P(x) are set by the poles of C(s) shifted by 2: y -> Riemann x^{rho-2} (envelope x^-3/2);
x -> dyadic poles of A at Re s = 1 -> x^-1 * periodic(log2 x), Riemann underneath."""
import numpy as np, mpmath as mp, json, sys
from series import A, B
X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**6
n = np.arange(X + 1, dtype=float); inv = np.zeros(X + 1); inv[1:] = 1/n[1:]
k = np.zeros(X + 1, dtype=int); k[1:] = np.floor(np.log2(np.arange(1, X + 1)) + 1e-12).astype(int)
H = np.cumsum(inv); idx = np.arange(2, X + 1)
a = np.zeros(X + 1); b = np.zeros(X + 1); a[idx] = H[idx - 1] - H[2**k[idx] - 1]; b[idx] = 1 - 2.0**(1 - k[idx])
cx = np.zeros(X + 1); cy = np.zeros(X + 1); sg = np.zeros(X + 1); sg[1] = 1
for m in range(1, X//2 + 1):
    nn = np.arange(2, X//m + 1)
    cx[m*nn] -= a[nn]*sg[m] + cx[m]/nn; cy[m*nn] -= b[nn]*sg[m] + cy[m]/nn; sg[m*nn] -= sg[m]
z2, z3 = mp.zeta(2), mp.zeta(3)
lim = dict(P0=float(1/z2), Px=float(-A(mp.mpf(2))/(z2*z3) + 1/(2*z3)), Py=float(-B(mp.mpf(2))/(z2*z3) + 1/(2*z3)))
P0 = np.cumsum(sg*inv**2); Px = np.cumsum(cx*inv**2 + sg*inv**3/2); Py = np.cumsum(cy*inv**2 + sg*inv**3/2)
lx = np.linspace(np.log(1e3), np.log(X - 1), 100000); xs = np.exp(lx).astype(int)
win = np.hanning(len(lx)); om = np.arange(5, 45, 0.02); out = dict(limits=lim, X=X)
def analyse(name, T, beta, detrend_x=False):
    y = T[xs] * xs**beta
    if detrend_x:   # remove x^-1 * dyadic harmonics, i.e. in y = T x^{3/2}: sqrt(x) * harmonics
        cols = [np.sqrt(xs)] + [np.sqrt(xs)*f(2*np.pi*m/np.log(2)*lx) for m in range(1, 13) for f in (np.cos, np.sin)]
        Am = np.array(cols).T; c, *_ = np.linalg.lstsq(Am, y, rcond=None); y = y - Am @ c
    q = np.array_split(y, 6); rms = [float(np.sqrt(np.mean(t**2))) for t in q]
    P = np.abs(np.array([np.sum((y - y.mean())*win*np.exp(-1j*o*lx)) for o in om]))
    pk = [i for i in range(1, len(om) - 1) if P[i] > P[i-1] and P[i] > P[i+1] and P[i] > 0.12*P.max()]
    out[name] = dict(beta=beta, rms=rms, peaks=[round(float(om[i]), 2) for i in pk], heights=[round(float(P[i]/P.max()), 2) for i in pk])
    print(f"{name}: tail*x^{beta} rms {np.round(rms, 4)}\n   peaks {out[name]['peaks']}\n   heights {out[name]['heights']}")
print("limits", lim, " partial sums at X:", P0[-1], Px[-1], Py[-1])
analyse("area", lim["P0"] - P0, 1.5)
analyse("Py", lim["Py"] - Py, 1.5)
analyse("Px_dyadic", lim["Px"] - Px, 1.0)
analyse("Px_detrended", lim["Px"] - Px, 1.5, detrend_x=True)
json.dump(out, open("results/moments.json", "w"), indent=1)
np.savez("results/moments_series.npz", x=xs, area=(lim["P0"]-P0)[xs], Px=(lim["Px"]-Px)[xs], Py=(lim["Py"]-Py)[xs])
