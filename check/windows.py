"""Windows: neighbourhoods of the known arrangement in the labels of its word, from the exact coordinates.
For each of the 8 symmetries of the square and each labelling (any hull vertex first, inner points along the rays from it) that gives the least word, a window = the cube of radius 1/R around the image, rounded inwards.
python3 windows.py arrangement.json R WORD_FILE WINDOW_FILE"""
import json, sys
from fractions import Fraction as F
from itertools import combinations
r=json.load(open(sys.argv[1])); R=F(sys.argv[2]); P=[(F(x),F(y)) for x,y in r['points']]; n=len(P); S=2**20; EPS=F(1,10**30)      # the root is known to better than 1e-38
D=lambda a,b,c:(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
G=[lambda p:p,lambda p:(p[1],1-p[0]),lambda p:(1-p[0],1-p[1]),lambda p:(1-p[1],p[0]),lambda p:(1-p[0],p[1]),lambda p:(p[1],p[0]),lambda p:(p[0],1-p[1]),lambda p:(1-p[1],1-p[0])]
def hull(Q):
    I=sorted(range(n),key=lambda i:Q[i]); A=[];B=[]
    for i in I:
        while len(A)>1 and D(Q[A[-2]],Q[A[-1]],Q[i])<=0: A.pop()
        A.append(i)
    for i in I[::-1]:
        while len(B)>1 and D(Q[B[-2]],Q[B[-1]],Q[i])<=0: B.pop()
        B.append(i)
    return A[:-1]+B[:-1]
best=None; out=[]
for g in G:
    Q=[g(p) for p in P]; H=hull(Q); h=len(H)
    for a in range(h):
        o=[H[(a+j)%h] for j in range(h)]; inn=[]
        for x in (i for i in range(n) if i not in H):      # rays from the first vertex, counterclockwise
            k=len(inn)
            while k and D(Q[o[0]],Q[x],Q[inn[k-1]])>0: k-=1
            inn.insert(k,x)
        L=[Q[i] for i in o+inn]; w=''.join('+' if D(*(L[i] for i in t))>0 else '-' for t in combinations(range(n),3))
        if best is None or w<best: best,out=w,[]
        if w==best: out.append(L)
def ints(c):                                                 # integer bounds strictly inside |x-c|<1/R, cut by the square
    lo=(c-1/R+EPS)*S; hi=(c+1/R-EPS)*S; return max(0,-((-lo.numerator)//lo.denominator)),min(S,hi.numerator//hi.denominator)
W=[]
for L in out:
    b=[ints(p[0])+ints(p[1]) for p in L]
    if b not in W: W.append(b)
open(sys.argv[3],'w').write(best+'\n'); open(sys.argv[4],'w').write('%d\n'%len(W)+'\n'.join(' '.join(map(str,x)) for b in W for x in b)+'\n'); print('word',best[:30]+'...','hull',h,'windows',len(W))
