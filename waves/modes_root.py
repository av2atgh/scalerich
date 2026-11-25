import math; from scipy.special import loggamma; W=2*math.pi/math.log(2)
def root(a,k):
    f=lambda s: loggamma(2*a)+loggamma(a+s)-loggamma(a)-loggamma(2*a+s)+math.log(2)+2j*math.pi*k
    s=1-(W*k)**2/(4*(2*a+1))*2.9/1+1j*W*k
    for _ in range(200):
        d=(f(s+1e-6)-f(s-1e-6))/2e-6; ds=f(s)/d; s-=ds
        if abs(ds)<1e-12: break
    return s
