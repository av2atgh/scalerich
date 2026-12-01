"""Time-domain check: an exponential chirp through a bank of N = 50 resonators (state space, exact ZOH discretisation),
demodulated by a lock-in, against the steady-state response H_N(w) = sum_{n<=N} mu(n) h(w/n) of the same bank.
Resonator n: x'' + (w_n/Q) x' + w_n^2 x = -y_b'' (relative displacement, base drive y_b), w_n = n.
Drive y_b = cos phi(t), phi = (wa/kappa)(e^{kappa t} - 1), instantaneous frequency w = wa e^{kappa t}."""
import numpy as np, json
from scipy.signal import cont2discrete, lfilter
Q = 5.0; N = 50; wa, wb = 2.0, 30.0; kappa = 0.005; dt = 0.01
T = np.log(wb/wa)/kappa; t = np.arange(0, T, dt)
w = wa*np.exp(kappa*t); phi = (wa/kappa)*(np.exp(kappa*t) - 1)
yb_dd = -(w**2)*np.cos(phi) - (kappa*w)*np.sin(phi)          # d^2/dt^2 cos(phi): phi' = w, phi'' = kappa w
u = -yb_dd
mu = np.array([0, 1, -1, -1, 0, -1, 1, -1, 0, 0, 1, -1, 0, -1, 1, 1, 0, -1, 0, -1, 0, 1, 1, -1, 0, 0, 1, 0, 0, -1, -1,
               -1, 0, 1, 1, 1, 0, -1, 1, 1, 0, -1, -1, -1, 0, 0, 1, -1, 0, 0, 0])
y = np.zeros_like(t)
for n in range(1, N + 1):
    if mu[n] == 0: continue
    A = np.array([[0, 1], [-n**2, -n/Q]]); B = np.array([[0], [1]]); C = np.array([[1, 0]]); D = np.array([[0]])
    Ad, Bd, Cd, Dd, _ = cont2discrete((A, B, C, D), dt, method="zoh")
    # simulate x[k+1] = Ad x + Bd u, y = Cd x
    x = np.zeros(2); xs = np.empty(len(t))
    b, a = np.zeros(3), np.zeros(3)
    # transfer function of the discrete system for speed
    from scipy.signal import ss2tf
    num, den = ss2tf(Ad, Bd, Cd, Dd)
    y += mu[n]*lfilter(num[0], den, u)
# lock-in: complex demodulation, moving average over a window of ~ 8 drive periods (varies with w): use 25 s
z = y*np.exp(-1j*phi); win = int(25/dt); ker = np.ones(win)/win
Z = 2*np.convolve(z, ker, mode="same")
H = np.array([np.sum(mu[1:N+1]*(ww/np.arange(1, N+1))**2/(1 - (ww/np.arange(1, N+1))**2 + 1j*(ww/np.arange(1, N+1))/Q)) for ww in w])
Hs = np.convolve(H, ker, mode="same")      # the lock-in averages H over its window: compare like with like
sel = (t > 60) & (t < T - 60)
rel = np.abs(Z[sel] - Hs[sel])/np.abs(Hs[sel])
print(f"samples {len(t)}, sweep {wa}->{wb} in {T:.0f} s; lock-in vs steady state: median rel. dev {np.median(rel):.4f}, 95% {np.quantile(rel, .95):.4f}")
step = 200
np.savez("results/chirp.npz", t=t[::step], w=w[::step], Z=Z[::step], H=H[::step], Hs=Hs[::step])
json.dump(dict(median_rel=float(np.median(rel)), q95=float(np.quantile(rel, .95))), open("results/chirp.json", "w"))
