"""Runs annealer.py --submit against a fake D-Wave client: estimate only, full run, resume. No network."""
import sys, os, tempfile, runpy, glob
R=os.path.abspath(os.path.join(os.path.dirname(__file__),'..')); sys.path.insert(0,R)
import dwave.system, annealer as A
nodes,edges,prop=A.fake_chip(); calls=[]
class Fake(A.OfflineSampler):
    def __init__(self,solver): super().__init__(nodes,edges,prop,kT=.2,ice=.02,bias=.1); self.solver=type('S',(),{'estimate_qpu_access_time':staticmethod(lambda n,**p:p['num_reads']*150.+15000)})
    def sample_ising(self,h,J,**p): calls.append(p['num_reads']); p={**p,'num_reads':min(p['num_reads'],60 if not J else 2)}; return super().sample_ising(h,J,**p)
dwave.system.DWaveSampler=Fake; os.chdir(tempfile.mkdtemp()); os.mkdir('results')
def go(*x):
    calls.clear(); sys.argv=['annealer.py','--submit','FAKE','--layouts','1','--nfields','3','--fields','1.6','1.8','--ufields','1.6','2.0',*x]
    try: runpy.run_path(f'{R}/annealer.py',run_name='__main__')
    except SystemExit as e: print('exit:',e)
    return len(calls)
assert go()==0 and not glob.glob('results/*'); print('no --yes: nothing sent, nothing written PASS')
n=go('--yes'); assert n==2*11+3*2*3,n; print('full run:',n,'problems, as estimated PASS')
assert go('--yes')==0; print('resume: nothing sent twice PASS')
f=sorted(glob.glob('results/annealer_raw_FAKE/side*'))[0]; os.remove(f); assert go('--yes')==1; print('one missing file: one problem sent PASS')
