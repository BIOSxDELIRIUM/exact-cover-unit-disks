#!/usr/bin/env python3
"""Second check: does a finite point set have an exact cover by open disks of radius r?
Input: first line E F G Rn Rd (|(x,y)|^2 = E x^2 + 2F xy + G y^2, r^2 = Rn/Rd), then integer points.
Written separately from the search program: works from pairs of the given points, exact integers, no hashing of states."""
import sys, math, itertools
import numpy as np
def traces(E,F,G,Rn,Rd,P):
    """all nonempty sets of points of P that one open disk of radius sqrt(Rn/Rd) can cut out"""
    n=len(P); assert len(set(P))==n; det=E*G-F*F; q2=lambda x,y:E*x*x+2*F*x*y+G*y*y
    def sign(p,q,s,sg):
        """sign of |s-c|^2 - r^2, where c is the centre of a circle of radius r through p and q (sg picks one of the two)"""
        dx,dy=q[0]-p[0],q[1]-p[1]; d2=q2(dx,dy); Sx,Sy=2*s[0]-p[0]-q[0],2*s[1]-p[1]-q[1]
        A=q2(Sx,Sy)-d2; B=sg*2*(dx*Sy-dy*Sx); Wn,Wd=det*(4*Rn-Rd*d2),Rd*d2      # A - B*sqrt(Wn/Wd)
        if B==0 or Wn==0: return (A>0)-(A<0)
        a,b=A*A*Wd,B*B*Wn
        if A<=0 and B>0: return -1
        if A>=0 and B<0: return 1
        t=(a>b)-(a<b); return t if A>0 else -t
    e1=math.sqrt(E); e2=(F/e1,math.sqrt(det/E)); X=[(x*e1+y*e2[0],y*e2[1]) for x,y in P]; r=math.sqrt(Rn/Rd)
    sets=set(); deg=0
    # every circle around a point meets another one, so every face, arc and vertex of the arrangement touches a vertex
    assert all(any(i!=j and Rd*q2(P[i][0]-P[j][0],P[i][1]-P[j][1])<4*Rn for j in range(n)) for i in range(n))
    for i,j in itertools.combinations(range(n),2):
        p,q=P[i],P[j]; d2=q2(q[0]-p[0],q[1]-p[1])
        if Rd*d2>4*Rn: continue
        for sg in ((1,) if Rd*d2==4*Rn else (1,-1)):
            ins=0; on=[]
            for k in range(n):
                t=sign(p,q,P[k],sg)
                if t<0: ins|=1<<k
                elif t==0: on.append(k)
            assert i in on and j in on
            if min(on)!=i or sorted(on)[1]!=j: continue                           # the same centre is met once
            h=math.sqrt(max(0.,Rn/Rd-d2/4)); D=math.sqrt(d2); ux,uy=(X[j][0]-X[i][0])/D,(X[j][1]-X[i][1])/D
            c=((X[i][0]+X[j][0])/2-sg*uy*h,(X[i][1]+X[j][1])/2+sg*ux*h)
            deg+=len(on)>2
            assert all(abs(math.hypot(X[k][0]-c[0],X[k][1]-c[1])-r)<1e-7 for k in on)
            if ins: sets.add(ins)                                                 # centre exactly here: boundary points stay out
            # moving the centre a little in direction u lets in the boundary points of the open half plane of u.
            # every such half plane can be turned until its edge meets a boundary point k (and perhaps the antipode of k)
            for k in on:
                side=[0,0]; anti=0
                for f in on:
                    if f==k: continue
                    if q2(P[k][0]-P[f][0],P[k][1]-P[f][1])*Rd==4*Rn: anti=1<<f; continue
                    an=(math.atan2(X[f][1]-c[1],X[f][0]-c[0])-math.atan2(X[k][1]-c[1],X[k][0]-c[0]))%(2*math.pi)
                    assert min(abs(an),abs(an-math.pi),abs(an-2*math.pi))>1e-6; side[an>math.pi]|=1<<f
                for J in side:
                    for t in (0,1<<k,anti):
                        if ins|J|t: sets.add(ins|J|t)
    return sets,deg,X

def main():
    global S,A,I,n,full,dead,nodes,found
    L=open(sys.argv[1]).read().split('\n'); E,F,G,Rn,Rd=map(int,L[0].split()); P=[tuple(map(int,l.split())) for l in L[1:] if l.strip()]
    sets,deg,X=traces(E,F,G,Rn,Rd,P); n=len(P)
    S=sorted(sets); print(f'points {n}, different sets cut out by one disk {len(S)}, centres with three or more points on the circle {deg}')
    W=(n+63)//64; M=(1<<64)-1; A=np.array([[s>>(64*w)&M for w in range(W)] for s in S],dtype=np.uint64)
    full=(1<<n)-1; I=np.array([[s>>k&1 for k in range(n)] for s in S],dtype=np.uint8)
    sys.setrecursionlimit(10000); dead=set(); nodes=0; found=[]
    def go(cov,cand,path):
        global nodes
        if cov==full: found.append(list(path)); return True
        if cov in dead: return False
        nodes+=1; cnt=I[cand].sum(axis=0,dtype=np.int32) if len(cand) else np.zeros(n,dtype=np.int32)
        cnt=np.where([cov>>k&1 for k in range(n)],1<<30,cnt); k=int(cnt.argmin())
        if cnt[k]:
            T=A[cand]
            for z in cand[I[cand,k]==1]:
                path.append(int(z))
                if go(cov|S[z],cand[~((T&A[z]).any(axis=1))],path): return True
                path.pop()
        dead.add(cov); return False
    ok=go(0,np.arange(len(S)),[]); print('nodes',nodes)
    if ok:
        F=found[0]; assert sum(bin(S[z]).count('1') for z in F)==n and __import__('functools').reduce(lambda a,b:a|b,(S[z] for z in F))==full
        print('EXACT COVER found, disks',len(F))
    else: print('NO exact cover')

if __name__=='__main__': main()
