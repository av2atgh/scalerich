"""Domain-wall energy dE(R) and its length between periodic and antiperiodic ground states. usage: stiffness.py rule sign seconds [seed block]; a block >0 adds samples at R>=24 only; fit.py joins blocks"""
import sys, time, json, numpy as np
from cells import System
rule,sign,T=sys.argv[1],sys.argv[2],float(sys.argv[3]); blk=int(sys.argv[4]) if len(sys.argv)>4 else 0; Rs=(24,32,48,64,96) if blk else (4,6,8,12,16,24,32,48,64,96); out={}; tag=f'_{blk}' if blk else ''
for R in Rs:
    t=time.time(); D=[];N=[];U=[];k=0
    while time.time()-t<T/len(Rs) and k<20000:
        S=System(R,R*10**5+20000*blk+k,rule,sign); (A,f),(B,g)=S.two(); D.append(2*abs(A-B)); N.append((f^g).sum()); U.append(min(A,B)/S.w.sum()); k+=1
    D=np.array(D);N=np.array(N,float); out[R]=dict(n=k,dE=D.mean(),e_dE=D.std()/k**.5,rms=float((D**2).mean()**.5),walls=N.mean(),e_walls=N.std()/k**.5,unsat=float(np.mean(U)),e_unsat=float(np.std(U)/k**.5))
json.dump(out,open(f'results/stiffness_{rule}_{sign}{tag}.json','w'),default=float)
print(rule,sign,blk,{R:v['n'] for R,v in out.items()})
