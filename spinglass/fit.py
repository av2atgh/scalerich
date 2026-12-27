"""Joins the blocks of stiffness.py and fits dE ~ R^theta, wall count ~ R^d_f for R>=lo. usage: fit.py rule sign"""
import sys, glob, json, numpy as np
rule,sign=sys.argv[1:3]; acc={}
for f in glob.glob(f'results/stiffness_{rule}_{sign}.json')+glob.glob(f'results/stiffness_{rule}_{sign}_[0-9]*.json'):
    for R,v in json.load(open(f)).items(): acc.setdefault(int(R),[]).append(v)
Rs=np.array(sorted(acc)); n=np.array([sum(v['n'] for v in acc[R]) for R in Rs]); T={}
for q in ('dE','walls','unsat'):
    m=np.array([sum(v['n']*v[q] for v in acc[R]) for R in Rs])/n; s2=np.array([sum(v['n']*(v['n']*v['e_'+q]**2+v[q]**2) for v in acc[R]) for R in Rs])/n-m**2; T[q]=(m,(s2/n)**.5)
print(rule,sign,'| R n dE walls unsat |',' | '.join(f"{R} {n[i]} {T['dE'][0][i]:.3f}({T['dE'][1][i]:.3f}) {T['walls'][0][i]:.1f}({T['walls'][1][i]:.1f}) {T['unsat'][0][i]:.4f}" for i,R in enumerate(Rs)))
for lo in (4,8,12,16,24):
    k=Rs>=lo; r=[]
    for q in ('dE','walls'):
        y,e=T[q]; X=np.c_[np.log(Rs[k]),np.ones(k.sum())]; w=(y/e)[k]; C=np.linalg.inv((X*w[:,None]**2).T@X); p=C@(X*w[:,None]**2).T@np.log(y[k]); r+=[p[0],C[0,0]**.5,(((np.log(y[k])-X@p)*w)**2).sum()]
    print(f'  R>={lo}: theta {r[0]:.3f}({r[1]:.3f}) chi2 {r[2]:.1f}  d_f {r[3]:.3f}({r[4]:.3f}) chi2 {r[5]:.1f}  dof {k.sum()-2}')
