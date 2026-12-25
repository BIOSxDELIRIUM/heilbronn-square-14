"""Exact derivation of every numerical bound used by run_enumeration.py (integers and fractions only).
Unit: m, the least determinant of the known arrangement in the unit square; a competitor has all determinants >= 1 in this unit.
python3 caps.py"""
from fractions import Fraction as F
from run_enumeration import CAPS, ENUM, TRI, COV
M=F(48607959241984973496403915620031167,10**36)                      # lower end of the interval proved by last/local_square.py
HULL=2/M; CONV,INSIDE8={11:F('34.5'),12:F('43.6')},F('22.5')         # the square has doubled area 2; the rest is proved by constants.sh: 11 and 12 points in convex position, a triangle with 7 (hence also more) points inside
assert 1/M<F(TRI)/1000<INSIDE8 and 1/(16*M*M)<F(COV)/10**6; print('single determinant %.5f, covariance %.6f; three hull vertices: %.4f < %s'%(1/M,1/(16*M*M),1/M,float(INSIDE8)))
assert HULL<CONV[12]; print('no 12 points in convex position: %.4f < %.1f, so the hull has at most 11 vertices'%(HULL,CONV[12])); top=11; U={14:{h:HULL for h in range(4,top+1)}}
for n in (14,13,12,11):
    if n<14:                                                         # deleting a hull vertex which exposes e points: h -> h-1+e, area falls by at least e+1
        U[n]={}
        for h in range(4,top+1):
            c=[U[n+1][h+1-e]-1-e for e in range(0,h) if h+1-e in U[n+1]]
            if c and max(c)>CONV.get(h,0): U[n][h]=max(c)            # otherwise that many points in convex position are impossible
    cap=CAPS[n][1] if n>11 else {h:F(c[0]*100) for h,c in ENUM.items()}
    assert set(U[n])==set(cap),(n,sorted(U[n]),sorted(cap)); assert all(F(cap[h],1000)>=U[n][h] for h in cap); print('n=%d'%n,{h:'%.4f<=%.3f'%(U[n][h],F(cap[h],1000)) for h in cap})
print('ALL BOUNDS HOLD')
