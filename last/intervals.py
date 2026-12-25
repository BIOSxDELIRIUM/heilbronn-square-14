"""Interval arithmetic with integer ends in units of 2^-240, and the exact tools used by local_exact.py."""
from fractions import Fraction as F
B=240; ONE=1<<B
class I:
    __slots__=('a','b')
    def __init__(s,a,b=None): s.a=a; s.b=a if b is None else b; assert s.a<=s.b
    @staticmethod
    def of(x):
        if isinstance(x,I): return x
        x=F(x); n=x.numerator<<B; return I(n//x.denominator,-((-n)//x.denominator))
    def __add__(s,o): o=I.of(o); return I(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return I(-s.b,-s.a)
    def __sub__(s,o): return s+(-I.of(o))
    def __rsub__(s,o): return I.of(o)-s
    def __mul__(s,o): o=I.of(o); p=(s.a*o.a,s.a*o.b,s.b*o.a,s.b*o.b); return I(min(p)>>B,-((-max(p))>>B))
    __rmul__=__mul__
    def inv(s): assert s.a>0 or s.b<0; p=[(ONE*ONE)//s.a,-((-ONE*ONE)//s.a),(ONE*ONE)//s.b,-((-ONE*ONE)//s.b)]; return I(min(p),max(p))
    def __truediv__(s,o): return s*I.of(o).inv()
    def pos(s): return s.a>0
    def abs(s): return I(0,max(-s.a,s.b)) if s.a<=0<=s.b else (s if s.a>0 else -s)
    def mag(s): return max(-s.a,s.b)
    def f(s): return (s.a+s.b)/2/ONE
def det(p,q,r): return (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])
def rnd(x,d=70): return F(round(x*10**d),10**d)
def inverse(A,d=60):
    n=len(A); M=[[F(x) for x in r]+[F(int(i==j)) for j in range(n)] for i,r in enumerate(A)]
    for j in range(n):
        k=max(range(j,n),key=lambda k:abs(M[k][j])); M[j],M[k]=M[k],M[j]; b=M[j][j]; M[j]=[rnd(v/b,90) for v in M[j]]
        for k in range(n):
            if k!=j and M[k][j]: c=M[k][j]; M[k]=[rnd(x-c*y,90) for x,y in zip(M[k],M[j])]
    return [[rnd(v,d) for v in r[n:]] for r in M]
def ldl(M):
    n=len(M)
    for j in range(n):
        d=M[j][j]; assert d.pos(),'pivot %d'%j; q=[M[i][j]/d for i in range(j+1,n)]
        for i in range(j+1,n):
            for k in range(j+1,i+1): M[i][k]=M[i][k]-q[i-j-1]*M[k][j]
    return min(M[j][j].a for j in range(n))/ONE
def sin_hi(x): return sum((-1)**k*x**(2*k+1)/fact(2*k+1) for k in range(15))      # odd number of terms: upper bound for 0<=x<=2.1
def fact(n): r=1; [r:=r*i for i in range(2,n+1)]; return r
def pi_bounds():
    at=lambda a,m:sum(F((-1)**k,(2*k+1)*a**(2*k+1)) for k in range(m)); lo=16*at(5,60)-4*at(239,61); hi=16*at(5,61)-4*at(239,60); return lo,hi
