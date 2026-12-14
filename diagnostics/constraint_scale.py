"""L2 constraint residuals relative to the L2 norms of the terms, on fixed shells."""
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

case,solver = map(Path,sys.argv[1:])
rays=subprocess.check_output([str(solver.resolve().with_name('rays')),str(case/'fields.dat')],universal_newlines=True).splitlines()
xc=np.fromstring(rays[0],sep=' ')[0]
geom=np.loadtxt(rays[1:])
groups=[]
for fraction in [.28,.62,.86,.96,.985]:
    radius=geom[:,3] if fraction>=.96 else np.repeat(5.9,len(geom))
    groups.append([xc,0,0]+(fraction*radius)[:,None]*geom[:,:3])
groups=np.array(groups)
steps=[.008,.004]
positions=np.stack([groups]+[groups+s*h*e for h in steps for e in np.eye(3) for s in [-1,1]])
with tempfile.TemporaryDirectory() as td:
    inp,out=Path(td)/'query',Path(td)/'out'
    np.savetxt(str(inp),positions.reshape(-1,3),fmt='%.17g')
    subprocess.run(['srun','-n',os.environ.get('SLURM_NTASKS','1'),str(solver.resolve()),str(case.resolve()),'--sample',str(inp),str(out)],check=True,stdout=subprocess.DEVNULL)
    with out.open() as f: rows=list(csv.DictReader(f))
assert all(r['region']=='star' for r in rows)
def field(k):return np.array([float(r[k]) for r in rows]).reshape(positions.shape[:-1])
P=field('psi')
K=np.stack([field('K_'+k) for k in ['xx','xy','xz','yy','yz','zz']],axis=-1)[... ,[[0,1,2],[1,3,4],[2,4,5]]]
A=K*P[...,None,None]**2
u=np.stack([field('U_'+c)[0] for c in 'xyz'],axis=-1)
W2=1/(1-P[0]**4*np.sum(u*u,axis=-1))
rhoh=field('rho')[0]*np.exp(field('H')[0])
source=2*np.pi*P[0]**5*(rhoh*W2-field('pressure')[0])
curv=np.sum(A[0]**2,axis=(-1,-2))/(8*P[0]**7)
momsrc=(8*np.pi*P[0]**10*rhoh*W2)[...,None]*u
for step,h in enumerate(steps):
    k=1+step*6
    second=[(P[k+2*j+1]+P[k+2*j]-2*P[0])/h**2 for j in range(3)]
    lap=sum(second)
    terms=[(A[k+2*j+1,...,j]-A[k+2*j,...,j])/(2*h) for j in range(3)]
    for l,radius in enumerate([.28,.62,.86,.96,.985]):
        norm=lambda a: np.linalg.norm(a[l].ravel())
        H=norm(lap+curv+source)/(norm(lap)+norm(curv)+norm(source))
        M=norm(sum(terms)-momsrc)/(sum(norm(x) for x in terms)+norm(momsrc))
        terms_H=sum(norm(x) for x in second)+norm(curv)+norm(source)
        abs_H=norm(lap+curv+source)/np.sqrt(lap[l].size)
        print('r_fraction',radius,'h',h,'normalized_H',H,'normalized_M',M,
              'H_by_directional_terms',norm(lap+curv+source)/terms_H,'H_abs_rms',abs_H,
              'H_matter_source_rms',norm(source)/np.sqrt(lap[l].size),flush=True)
