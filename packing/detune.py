"""Detuning the arithmetic rule. Signed one-generation series with weight z per generation and a fraction p of
random (uniform) splits: exponents = roots of 1 - z[(1-p)(zeta(s)-1) + p*2/(s+1)] = 0  (p in the packing's variable s,
an illustrative mixture). At z = -1, p = 0: zeta(s) = 0, the Riemann zeros on Re s = 1/2.
Track the first 8 zeros as z = -1 + dz and as p grows: do their real parts stay locked at 1/2?"""
import mpmath as mp, json
mp.mp.dps = 20
z0 = [mp.zetazero(k) for k in range(1, 9)]
def F(s, z, p): return 1 - z*((1 - p)*(mp.zeta(s) - 1) + p*2/(s + 1))
out = {}
def track(param):
    res = []; cur = list(z0)
    for val in param["values"]:
        new = []
        for r in cur:
            z, p = (val, 0.0) if param["name"] == "z" else (-1.0, val)
            new.append(mp.findroot(lambda s: F(s, z, p), r))
        cur = new; res.append([val, [float(mp.re(r)) for r in cur], [float(mp.im(r)) for r in cur]])
    return res
for name, vals in (("z", [-1.0, -0.98, -0.95, -0.9, -0.8]), ("p", [0.0, 0.01, 0.03, 0.1, 0.2])):
    out[name] = track(dict(name=name, values=vals))
    print(f"detune {name}:")
    for v, re_, im_ in out[name]:
        print(f"  {name}={v:+.2f}  Re s of zeros 1..8: {[round(x, 3) for x in re_]}")
json.dump(out, open("results/detune.json", "w"), indent=1)
