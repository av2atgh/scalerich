"""The scale-rich recursion (recursive cell division, area split U, 1-U) in the packing's terms.
Count the cells (all generations, root included) with area >= 1/x; signed = (-1)^generation.
One generation: f(s) = E[U^s + (1-U)^s] (s conjugate to the area threshold x). Unsigned 1/(1-f), signed 1/(1+f).
(1) uniform U (Cowan; SR model): f = 2/(s+1) -> unsigned (s+1)/(s-1): mean N(x) = 2x - 1;
    signed (s+1)/(s+3): mean S(x) = 1/3 + (2/3) x^-3. Rational: no complex exponents, no oscillation. Monte Carlo check.
(2) fixed Pisot splits r = theta^-p, 1-r = theta^-q (classes/): u = theta^-s, f = u^p + u^q;
    signed 1/(1 + u^p + u^q): exponents from the roots u_j: Re s = -ln|u_j|/ln theta, frequencies arg/ln theta."""
import numpy as np, json
rng = np.random.default_rng(1)
out = {}
# (1) uniform splits, Monte Carlo on areas (shape-independent split law: areas follow the 1D process, Cowan)
xs = np.array([3., 10., 30., 100., 300., 1000., 3000.])
T = 3000; Ssum = np.zeros(len(xs)); Nsum = np.zeros(len(xs)); S2 = np.zeros(len(xs))
for t in range(T):
    area = np.array([1.0]); gen = 0; S = np.zeros(len(xs)); N = np.zeros(len(xs))
    while area.size:
        cnt = (area[None, :] >= 1/xs[:, None]).sum(1)
        S += (-1)**gen*cnt; N += cnt
        area = area[area >= 1/xs.max()]
        U = rng.random(area.size); area = np.concatenate([U*area, (1 - U)*area]); gen += 1
    Ssum += S; Nsum += N; S2 += S**2
mS = Ssum/T; eS = np.sqrt(S2/T - mS**2)/np.sqrt(T)
out["uniform"] = dict(x=xs.tolist(), mean_signed=mS.tolist(), se=eS.tolist(), pred_signed=(1/3 + 2/3*xs**-3).tolist(),
                      mean_count=(Nsum/T).tolist(), pred_count=(2*xs - 1).tolist())
print("uniform splits (SR / Cowan), %d trees" % T)
for x, m, e, n in zip(xs, mS, eS, Nsum/T):
    print(f"  x={x:6.0f}  signed {m:+.4f} +- {e:.4f}  pred {1/3+2/3*x**-3:+.4f}   count {n:8.1f} pred {2*x-1:8.0f}")
# (2) Pisot splits
cases = {"golden (2,1)": (2, 1), "(3,1)": (3, 1), "plastic (3,2)": (3, 2), "(4,1)": (4, 1)}
out["pisot"] = {}
for name, (p, q) in cases.items():
    th = max(np.roots([1] + [0]*(q - 1) + [-1] + [0]*(p - q - 1) + [-1]).real)   # x^p - x^{p-q} - 1
    # check: theta^-p + theta^-q = 1
    assert abs(th**-p + th**-q - 1) < 1e-12
    poly = np.zeros(p + 1); poly[0] = 1; poly[p - q] += 1; poly[p] += 1          # u^p + u^q + 1 (highest first)
    roots = np.roots(poly)
    ex = [dict(re_s=float(-np.log(abs(u))/np.log(th)), freq=float(abs(np.angle(u))/np.log(th))) for u in roots]
    ex = sorted({(round(e["re_s"], 4), round(e["freq"], 4)) for e in ex}, reverse=True)
    out["pisot"][name] = dict(theta=float(th), exponents=ex)
    print(f"{name}: theta={th:.4f}; signed 1/(1+u^{p}+u^{q}), u=theta^-s: (Re s, freq in ln x) = {ex}")
# golden exact check by direct deterministic division
th = (1 + 5**0.5)/2
def signed_golden(x):
    S = 0; stack = [(1.0, 0)]
    while stack:
        a, g = stack.pop()
        if a < 1/x: continue
        S += (-1)**g; stack += [(a/th**2, g + 1), (a/th, g + 1)]
    return S
K = np.arange(0, 22); vals = [signed_golden(th**k*1.0000001) for k in K]
out["golden_exact"] = dict(k=K.tolist(), signed=vals)
print("golden exact signed count at x = tau^k, k=0..21:", vals)
json.dump(out, open("results/sr_recursion.json", "w"), indent=1)
