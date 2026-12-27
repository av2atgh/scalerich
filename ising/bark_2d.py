"""2D Barkhausen exponents with a demagnetising field, unmodified division rules. bark_2d.py rule p/sigma samples
P(S) ~ S^-tau exp(-S/S0) fitted by maximum likelihood on S >= 3 mean domains; 'peak' = reversed fraction .35-.65, 'loop' = whole branch."""
import sys
from bark_power import *
from scipy.optimize import minimize
def fit(S,smin):
    x=np.log(S[S>=smin]/smin); n=len(x)
    if n<100: return np.nan,np.nan,np.nan,n
    g=np.linspace(0,np.log(4e6/smin),4000); d=g[1]-g[0]
    f=lambda q:(lambda t,b:t*x.mean()+np.exp(b)*np.exp(x).mean()+np.log((np.exp((1-t)*g-np.exp(b)*np.exp(g))).sum()*d) if -20<b<5 else 1e9)(*q)
    r=minimize(f,(1.3,-5.),method='Nelder-Mead',options=dict(xatol=1e-4,fatol=1e-10)); h=1e-3; H=np.zeros((2,2)); q=r.x; E=np.eye(2)*h
    for i in range(2):
        for j in range(2): H[i,j]=(f(q+E[i]+E[j])-f(q+E[i]-E[j])-f(q-E[i]+E[j])+f(q-E[i]-E[j]))/4/h/h
    try: e=np.sqrt(np.linalg.inv(H)[0,0]/n)
    except Exception: e=np.nan
    return q[0],e,np.exp(-q[1])*smin,n
if __name__=='__main__':
    L=2048;N=65536;sg=.3;a=64; rule=sys.argv[1]; ps=float(sys.argv[2]); R=[]
    for sd in range(int(sys.argv[3])): Jr,Jd=couple(partition(L,N,rule,sd),ps*sg); R.append(order(L,Jr,Jd,np.random.default_rng(sd+9).normal(0,sg,L*L))[0])
    for kap in (1e-6,3e-6,1e-5):
        o=[]
        for w in ((.35,.65),(0,1)): t=fit(np.concatenate([jumps(r,kap,*w) for r in R]),3*a); o.append(f'tau={t[0]:.2f}({t[1]:.2f}) S0/a={t[2]/a:.0f} n={t[3]}')
        print(rule,ps,f'{kap:.0e}','peak',o[0],'| loop',o[1],flush=True)
