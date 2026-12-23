#!/usr/bin/env python3
"""Lower bound inside the 10 x 17 array: no set of fewer than 138 of its points lacks an exact cover.
Each line of the certificate names an error set C and disks that cover every point outside C exactly once.
A set of array points that misses C is therefore exactly covered, so every set without an exact cover meets every C.
The smallest set that meets all C is found by an integer program."""
import sys,numpy as np
from verify_cover import traces
L=open(sys.argv[1]).read().split('\n'); E,F,G,Rn,Rd=map(int,L[0].split()); P=[tuple(map(int,l.split()[1:])) for l in L[1:] if l and l[0]!='C']; n=len(P)
T,_,_=traces(E,F,G,Rn,Rd,P); print('points',n,'sets cut out by one disk',len(T)); cuts=[]
for l in L[1:]:
    if not l.startswith('C'): continue
    a,b=l[1:].split('|'); C=set(map(int,a.split())); D=[sum(int(w,16)<<(64*i) for i,w in enumerate(d.split('.'))) for d in b.split()]
    assert all(d in T for d in D),'a disk of the certificate is not realizable'
    assert all(sum(d>>p&1 for d in D)==1 for p in range(n) if p not in C),'a point outside C is not covered exactly once'
    cuts.append(C)
print('error sets checked',len(cuts))
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csr_matrix
r=[i for i,C in enumerate(cuts) for _ in C]; c=[p for C in cuts for p in C]
m=milp(np.ones(n),constraints=LinearConstraint(csr_matrix((np.ones(len(r)),(r,c)),shape=(len(cuts),n)),lb=1),integrality=np.ones(n),bounds=Bounds(0,1),options=dict(mip_rel_gap=0))
print(m.message,'smallest set meeting all of them:',round(m.fun),'lower bound',m.mip_dual_bound)
