"""Corruption of the proof stream: every corrupted copy must be rejected by the checker.
python3 corrupt_stream.py H CAP10 PART PARTS LEVEL COUNT SEED      (enumeration for 11 points; run from the package root)"""
import random, struct, subprocess, sys
from collections import Counter
h,cap,part,parts,lev,num,seed=map(int,sys.argv[1:8]); m=11-h; B='./build/'; P=[str(part),str(parts)] if parts>1 else []
raw=subprocess.run([B+'search_stream','11',str(h),'square14-child']+P,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,check=True).stdout; rg=random.Random(seed)
chk=lambda b,c=cap*100:subprocess.run([B+'verify_stream','tree','11',str(h),str(c),'20573','26452506',str(part),str(parts),str(lev)],input=b,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
r=chk(raw); assert r.returncode==0,r.stderr; print('original stream accepted,',len(raw),'bytes')
# parse: list of nodes (kind, start, end of the subtree, end of the record)
nodes=[]; roots=[]
def walk(p,root=False):
    st=[(p,None)]
    q=p; op=raw[q:q+1]; i=len(nodes); nodes.append([op,q,None,None])
    if op==b'S': e=q+3; nodes[i][3]=e; a=walk(e); b=walk(a); nodes[i][2]=b; return b
    if op==b'X': L=struct.unpack('<I',raw[q+1:q+5])[0]; e=q+5+L
    else: assert op in (b'N',b'C',b'O',b'W'),(op,q); e=q+1
    nodes[i][2]=nodes[i][3]=e; return e
sys.setrecursionlimit(100000); p=0
while raw[p:p+1]==b'R': s=p; p=walk(p+1+m*h); roots.append((s,p))
assert raw[p:]==b'E'; X=[n for n in nodes if n[0]==b'X' and n[3]-n[1]>200]; S=[n for n in nodes if n[0]==b'S']; W_=[n for n in nodes if n[0]==b'W']; live=[(s,e) for s,e in roots if raw[s+1+m*h:s+2+m*h]!=b'N']
def recs(a,b):
    o=[]
    while a<b:
        k=raw[a]
        if k==1: L=11
        elif k==2: L=8+4*raw[a+3]
        else: c=struct.unpack('<H',raw[a+1+2*h:a+3+2*h])[0]; L=1+2*h+2+4*c+4
        o.append((k,a,a+L)); a+=L
    return o
def cut(a,b,z=b''): return raw[:a]+z+raw[b:]
def m_root(): s,e=rg.choice(roots if lev==0 else live); return cut(s,e)
def m_branch(): n=rg.choice(S); i=nodes.index(n)+1; return cut(nodes[i][1],nodes[i][2])
def m_empty(): n=rg.choice(X); return cut(n[1],n[3],b'X'+struct.pack('<I',0))
def m_zero():
    n=rg.choice(X); b=bytearray(raw)
    for k,a,e in recs(n[1]+5,n[3]): b[e-4:e]=b'\0\0\0\0'
    return bytes(b)
def m_ident():
    n=rg.choice(X); b=bytearray(raw)
    for k,a,e in recs(n[1]+5,n[3]):
        if k==1: v=struct.unpack('<I',raw[a+1:a+5])[0]; b[a+1:a+5]=struct.pack('<I',(v+4*rg.randrange(1,900))%(4*2310))
    return bytes(b)
def m_sum():
    n=rg.choice(X); b=bytearray(raw); R=[x for x in recs(n[1]+5,n[3]) if x[0]==2]
    if not R: return None
    k,a,e=rg.choice(R); v=struct.unpack('<H',raw[a+4:a+6])[0]; b[a+4:a+6]=struct.pack('<H',v%165+1); return bytes(b)
def m_conf(): n=rg.choice(X); return cut(n[1],n[3],b'C')
def m_occ(): n=rg.choice(X); return cut(n[1],n[3],b'O')
def m_hide(): n=rg.choice(W_) if W_ else None; return n and cut(n[1],n[3],rg.choice([b'C',b'O',b'X'+struct.pack('<I',0)]))
def m_extra(): return raw+b'E'
def m_trunc(): return raw[:rg.randrange(len(raw)//2,len(raw)-1)]
def m_split(): n=rg.choice(S); return cut(n[1]+1,n[1]+3,struct.pack('<H',1))
def m_flip():
    n=rg.choice(X); R=[x for x in recs(n[1]+5,n[3]) if x[0]==1]
    if not R: return None
    b=bytearray(raw)
    for k,a,e in R: b[a+1]=(b[a+1]&~3)|((b[a+1]&3)+1)%3
    return bytes(b)
M=dict(root_missing=m_root,branch_missing=m_branch,empty_certificate=m_empty,zero_multipliers=m_zero,other_identities=m_ident,wrong_sum=m_sum,false_contradiction=m_conf,false_occupancy=m_occ,word_hidden=m_hide,trailing_data=m_extra,truncated=m_trunc,split_on_known=m_split,other_term=m_flip); tot=Counter(); ok=Counter(); why={}
for i in range(num):
    for k,f in M.items():
        b=f()
        if b is None or b==raw: continue
        r=chk(b); tot[k]+=1
        if r.returncode!=0: ok[k]+=1; why.setdefault(k,r.stderr.decode().strip()[-60:])
r=chk(raw,cap*100+1500); print('hull cap raised by 1.5:', 'rejected' if r.returncode else 'accepted')
for k in M: print('%-24s rejected %d of %d   %s'%(k,ok[k],tot[k],why.get(k,'')))
print('TOTAL',sum(tot.values()),'rejected',sum(ok.values()))
