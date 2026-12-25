"""Nothing true is thrown out: real configurations in the square with least determinant >= m must be present in the lists of words.
1) the arrangement of 14 points and all its subsets obtained by deleting hull vertices down to 11 points; 2) random walks among feasible configurations of 11, 12, 13 points (double, with a margin).
python3 real_configurations.py LISTS_DIR arrangement14.json SECONDS SEED      lists in least form: glue_again N J vid"""
import json, sys, time, numpy as np
from fractions import Fraction as F
from itertools import combinations
M14=0.048607959241984973; TRI=20.573
CAPS={11:{4:38.2,5:38.2,6:38.2,7:38.2,8:38.2,9:37.2,10:36.2,11:35.2},12:{**{h:39.146 for h in range(4,10)},10:38.146,11:37.146},13:{**{h:40.146 for h in range(4,11)},11:39.146},14:{h:41.146 for h in range(4,12)}}
W=sys.argv[1]; L={n:set(l.strip() for l in open(W+'/list%d'%n)) for n in (11,12,13,14)}; print('words',{n:len(v) for n,v in L.items()})
cr=lambda o,a,b:(a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
def hull(P):
    I=sorted(range(len(P)),key=lambda i:tuple(P[i])); A=[];B=[]
    for i in I:
        while len(A)>1 and cr(P[A[-2]],P[A[-1]],P[i])<=0: A.pop()
        A.append(i)
    for i in I[::-1]:
        while len(B)>1 and cr(P[B[-2]],P[B[-1]],P[i])<=0: B.pop()
        B.append(i)
    return A[:-1]+B[:-1]
T={n:np.array(list(combinations(range(n),3))) for n in range(11,15)}
def signs(P,o):
    Q=np.asarray(P)[o]; t=T[len(o)]; a,b,c=Q[t[:,0]],Q[t[:,1]],Q[t[:,2]]; return (b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0])
def canon(P):
    H=hull(P); h=len(H); inn=[i for i in range(len(P)) if i not in H]; best=None
    for i in range(h):
        for s in (1,-1):
            o=[H[(i+s*j)%h] for j in range(h)]; r=[]
            for j in inn:
                k=len(r)
                while k and s*cr(P[o[0]],P[j],P[r[k-1]])>0: k-=1
                r.insert(k,j)
            w=((s*signs(P,o+r))<0).tobytes(); best=w if best is None or w<best else best
    return h,'%d %s'%(h,''.join('-' if x else '+' for x in best))
def area2(P): H=hull(P); return sum(P[H[i]][0]*P[H[i-1]][1]*-1+P[H[i-1]][0]*P[H[i]][1] for i in range(len(H)))
R=[(float(F(x)),float(F(y))) for x,y in json.load(open(sys.argv[2]))['points']]; level={tuple(range(14))}
for n in (14,13,12,11):
    miss=0
    for q in level:
        P=[R[i] for i in q]; h,w=canon(P); assert h in CAPS[n] and area2(P)/M14<=CAPS[n][h]+1e-9; miss+=w not in L[n]
    print('arrangement without %d vertices: subsets %d, missing from the list %d'%(14-n,len(level),miss)); assert miss==0
    level={tuple(x for x in q if x!=q[v]) for q in level for v in hull([R[i] for i in q])}
rg=np.random.default_rng(int(sys.argv[4])); t0=time.time(); lim=float(sys.argv[3]); seen={n:set() for n in (11,12,13)}; bad=0; steps={11:0,12:0,13:0}; over={11:0,12:0,13:0}
def mind(P): return np.abs(signs(P,list(range(len(P))))).min()
while time.time()-t0<lim:
    n=int(rg.choice([11,11,12,12,13])); start=rg.random()<0.7
    if start: # start from a subset of the arrangement: delete hull vertices one by one
        q=list(range(14))
        while len(q)>n: H=hull([R[i] for i in q]); q.pop(int(rg.choice(H)))
        P=np.array([R[i] for i in q])
    else: P=np.clip(rg.uniform(-0.15,1.15,size=(n,2)),0,1)
    P=np.asarray(P,float); m=mind(P); amp=0.3; ok=start
    for k in range(0 if start else 20000):                              # raise the least determinant to m
        i=rg.integers(n); Q=P.copy(); Q[i]=np.clip(Q[i]+rg.normal(size=2)*amp,0,1); q=mind(Q)
        if q>=m: P,m=Q,q
        if k%200==199: amp=max(amp*0.93,0.003)
        if m>M14*1.0001: ok=True; break
    if not ok: continue
    for k in range(6000):                               # walk among feasible configurations
        i=rg.integers(n); Q=P.copy(); Q[i]=np.clip(Q[i]+rg.normal(size=2)*rg.choice([.3,.1,.03,.01]),0,1)
        if mind(Q)<=M14*1.00001: continue
        H=hull(Q); fit=len(H) in CAPS[n] and area2(Q)/M14<=CAPS[n][len(H)]-1e-6
        if not fit:
            over[n]+=1
            if not start: P=Q
            continue
        P=Q; steps[n]+=1
        key=(signs(P,list(range(n)))>0).tobytes()
        if key in seen[n]: continue
        seen[n].add(key); h,w=canon(P)
        if w not in L[n]:
            bad+=1; print('MISSING',n,h,area2(P)/M14,w[:40])
print('feasible steps',steps,'above the hull cap',over,'sign tables tested',{n:len(v) for n,v in seen.items()},'missing',bad); assert bad==0
