"""14 points in a square: the exact part at the known arrangement (Mark Beyleveld, 2006; coordinates in the field Q(a), 8a^3-12a^2-12a+1=0, in the form published by Rhys Chappell).
1) the 26 equal triangles and the contacts are checked in the field, all strict inequalities with intervals; 2) positive multipliers: five are fixed as fractions, the other 29 come from a square interval system;
3) second-order test (NOTE, section 5): no other competitor has all coordinates within 1/128 of the arrangement; 4) the numbers handed to the search; 5) the widths used for equality.
Standard library only. python3 last/local_square.py arrangement.json"""
import json, sys
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from intervals import I, ONE, ldl, rnd, inverse
MIN=[F(1),F(-12),F(-12),F(8)]
class A:                                                             # element of the field Q(a)
    def __init__(s,*c): s.c=[F(x) for x in c]+[F(0)]*(3-len(c))
    def __add__(s,o): o=o if isinstance(o,A) else A(o); return A(*[x+y for x,y in zip(s.c,o.c)])
    __radd__=__add__
    def __neg__(s): return A(*[-x for x in s.c])
    def __sub__(s,o): return s+(-(o if isinstance(o,A) else A(o)))
    def __rsub__(s,o): return A(o)-s
    def __mul__(s,o):
        o=o if isinstance(o,A) else A(o); r=[F(0)]*5
        for i,x in enumerate(s.c):
            for j,y in enumerate(o.c): r[i+j]+=x*y
        for k in (4,3):
            q=r[k]/MIN[3]
            for i in range(4): r[k-3+i]-=q*MIN[i]
        return A(*r[:3])
    __rmul__=__mul__
    def __truediv__(s,q): return A(*[x/q for x in s.c])
    def zero(s): return not any(s.c)
    def iv(s): return I.of(s.c[0])+AI*s.c[1]+AI*AI*s.c[2]
lo,hi=F(77620,10**6),F(77621,10**6); p=lambda x:sum(c*x**i for i,c in enumerate(MIN)); assert p(lo)>0>p(hi)                      # the root near 0.0776206
for _ in range(260):
    t=(lo+hi)/2
    if p(t)>0: lo=t
    else: hi=t
AI=I(I.of(lo).a,I.of(hi).b); a=A(0,1); a2=a*a
s=(1-a+2*a2)/5; u=(5-12*a+4*a2)/14; v=(9+26*a+38*a2)/35; w=(1+4*a+12*a2)/10; h2=A(F(1,2)); z=A(0); e=A(1)
raw={0:(a,z),1:(1-a,e),2:(1-a,z),3:(a,e),4:(z,s),5:(e,1-s),6:(e,s),7:(z,1-s),8:(u,v),9:(1-u,1-v),10:(1-u,v),11:(u,1-v),12:(h2,w),13:(h2,1-w)}
P=[raw[i] for i in (7,4,0,2,6,5,1,3,8,9,10,11,12,13)]; n=14; h=8; d=28; WALL=[(1,0,0),(0,1,0),(-1,0,1),(0,-1,1)]; CON=[[0,1],[2,3],[4,5],[6,7]]      # counterclockwise hull first; walls x>=0, y>=0, x<=1, y<=1 and their contacts
det=lambda p,q,r:(q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])
m=2*(F(1,20)-F(3,10)*a-F(2,5)*a2); mi=m.iv(); assert ((((320*(m/2)+768)*(m/2))-60)*(m/2)+1).zero(); T=[]; nx=None; pi=[(x.iv(),y.iv()) for x,y in P]
for t in combinations(range(n),3):
    D=det(*(P[i] for i in t)); di=det(*(pi[i] for i in t)); g=1 if di.pos() else -1; assert (di*g).pos()
    if (D*g-m).zero(): T.append(t if g>0 else (t[0],t[2],t[1]))
    else: assert (di*g-mi).pos(),t; r=(di*g/mi).a/ONE; nx=r if nx is None else min(nx,r)
q=len(T); assert q==26; print('least determinant m = 2A in [%d,%d]e-36, A root of 320A^3+768A^2-60A+1; equal triangles %d, the next is larger by a factor %.6f'%(mi.a*10**36//ONE,-((-mi.b*10**36)//ONE),q,nx))
for k,(x,y,c) in enumerate(WALL):
    for i in range(n): S=P[i][0]*x+P[i][1]*y+c; assert S.zero() if i in CON[k] else S.iv().pos()
for i in range(h):
    for k in range(n):
        if k not in (i,(i+1)%h): assert det(pi[i],pi[(i+1)%h],pi[k]).pos()
B=[(i,k) for k,x in enumerate(CON) for i in x]; N=q+len(B); O=I(0); G=[]                                                      # gradients of the active constraints
for x,y,c in T:
    r=[O]*d
    for i,j,k in ((x,y,c),(y,c,x),(c,x,y)): r[2*i]=pi[j][1]-pi[k][1]; r[2*i+1]=pi[k][0]-pi[j][0]
    G.append(r)
for i,k in B: r=[O]*d; r[2*i]=I.of(WALL[k][0]); r[2*i+1]=I.of(WALL[k][1]); G.append(r)
fx={7:F(8059,10**6),12:F(8059,10**6),20:F(8059,10**6),22:F(8059,10**6),25:F(73753,10**6)}; piv=[k for k in range(N) if k not in fx]; assert len(piv)==d+1      # any choice that ends with positive weights is valid
Mi=[[G[k][j] for k in piv] for j in range(d)]+[[I.of(1 if k<q else 0) for k in piv]]; rh=[O-sum((G[k][j]*f for k,f in fx.items()),O) for j in range(d)]+[I.of(1-sum(f for k,f in fx.items() if k<q))]
Q=inverse([[F(x.a+x.b,2*ONE) for x in r] for r in Mi]); x0=[rnd(sum(F(x)*F(r.a+r.b,2*ONE) for x,r in zip(row,rh))) for row in Q]; rad=F(1,10**40); K0=len(piv)
for i in range(K0):                                                  # Krawczyk: x0 + rad*[-1,1]^29 contains the exact solution
    t=sum((I.of(Q[i][k])*(rh[k]-sum((Mi[k][j]*x0[j] for j in range(K0)),O)) for k in range(K0)),O)
    for j in range(K0): t=t+(I.of(int(i==j))-sum((I.of(Q[i][k])*Mi[k][j] for k in range(K0)),O))*(I.of(rad)*I(-ONE,ONE))
    assert t.mag()<I.of(rad).a
L=[None]*N
for i,k in enumerate(piv): L[k]=I.of(x0[i])+I.of(rad)*I(-ONE,ONE)
for k,f in fx.items(): L[k]=I.of(f)
assert all(x.pos() for x in L); print('stationary with positive multipliers, the least %.6f'%min(x.f() for x in L)); H=[[O]*d for _ in range(d)]
for (x,y,c),t in zip(T,L[:q]):
    for i,j in ((x,y),(y,c),(c,x)):
        for r,k,g in ((2*i,2*j+1,1),(2*j,2*i+1,-1)): H[r][k]=H[r][k]+t*g; H[k][r]=H[k][r]+t*g
R,rho,eps=F(1,128),10,F(1,60); assert rho*(6*R+12*R*R)<1 and 16*rho*R*R<eps and (mi-6*R-4*R*R).pos()
K=[[x*F(-1,2) for x in r] for r in H]
for w_,r in zip(L,G):
    nz=[i for i in range(d) if r[i].a or r[i].b]
    for i in nz:
        for j in nz: K[i][j]=K[i][j]+w_*r[i]*r[j]*rho
for i in range(d): K[i][i]=K[i][i]-eps
print('UNIQUENESS: alone in the cube of half-width %s (rho %s, eps %s, least pivot %.4f)'%(R,rho,eps,ldl(K)))
TH=2**40*48607959241//10**12; assert (mi-F(TH,2**40)).pos() and (mi*F('41.146')-2).pos() and (mi*F('20.573')-1).pos() and (16*mi*mi*F('26.452506')-1).pos(); print('search threshold %d/2^40 is below m; 2/m < 41.146, 1/m < 20.573, 1/(16 m^2) < 26.452506'%TH)
gap=[(1-2*s).iv(),(1-2*a).iv()]; assert all((x-F(1,2)).pos() for x in gap); print('EQUALITY: width in direction (x,y) at least max(|x|+%.4f|y|, |y|+%.4f|x|), larger than the length unless x y = 0'%tuple(x.f() for x in gap))
json.dump(dict(points=[[str(F(x.a+x.b,2*ONE)) for x in p] for p in pi],T=[list(t) for t in T],R=str(R)),open(sys.argv[1],'w'))
