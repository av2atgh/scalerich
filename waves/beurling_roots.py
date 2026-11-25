import numpy as np
from math import log
def roots(r,T):
    q=1-r; s=(np.linspace(-3,1.05,60)[:,None]+1j*np.arange(0.3,T,0.15)[None,:]).ravel()
    for _ in range(60):
        f=1-r**s-q**s; d=-(r**s*log(r)+q**s*log(q)); st=f/d; s=s-np.clip(abs(st),0,1)*np.exp(1j*np.angle(st))
    ok=(abs(1-r**s-q**s)<1e-9)&(s.imag>0.01)&(s.imag<T); u=np.unique(np.round(s[ok],6)); return u[np.argsort(u.imag)]
