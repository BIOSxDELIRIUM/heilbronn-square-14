"""Corruption of the proofs for whole words (12..14 points): every corrupted copy must be rejected.
python3 corrupt_words.py JOINED N H MODE CAP TRI COV COUNT SEED      words are taken from JOINED (lines "h word"); run from the package root"""
import random, struct, subprocess, sys, tempfile, os
from collections import Counter
J,n,h,mode,cap,tri,cov,num,seed=sys.argv[1],*map(int,sys.argv[2:4]),sys.argv[4],*map(int,sys.argv[5:10]); B='./build/'; rg=random.Random(seed); ws=[l.split()[1] for l in open(J) if int(l.split()[0])==h][:400]; assert ws; d=tempfile.mkdtemp(prefix='corrupt-')
raw=subprocess.run([B+'search_words',mode,str(h)],input=('%d\n%s\n'%(len(ws),'\n'.join(ws))).encode(),stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,check=True).stdout
def chk(b,words=ws,c=cap):
    f=d+'/w'; open(f,'w').write('\n'.join(words)+'\n'); return subprocess.run([B+'verify_stream','words',str(n),str(h),str(c),str(tri),str(cov),f],input=b,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
r=chk(raw); assert r.returncode==0,r.stderr; left=r.stdout.decode().split(); print('original accepted: words',len(ws),'left',len(left),r.stderr.decode().strip())
N=[]; p=0
while raw[p:p+1]!=b'E':
    op=raw[p:p+1]; e=p+5+struct.unpack('<I',raw[p+1:p+5])[0] if op==b'X' else p+1; assert op in (b'X',b'C',b'O',b'W'); N.append((op,p,e)); p=e
assert len(N)==len(ws) and p==len(raw)-1; X=[i for i,x in enumerate(N) if x[0]==b'X']; V=[i for i,x in enumerate(N) if x[0]==b'W']; cut=lambda i,z: raw[:N[i][1]]+z+raw[N[i][2]:]
def empty(): return cut(rg.choice(X),b'X'+struct.pack('<I',0)),ws
def swap():
    i,j=rg.sample(X,2); return cut(i,raw[N[j][1]:N[j][2]]),ws
def fake(): return cut(rg.choice(X+V),b'C'),ws
def occ(): return cut(rg.choice(X+V),b'O'),ws
def hide():
    if not V: return None
    return cut(rg.choice(V),raw[N[rg.choice(X)][1]:N[rg.choice(X)][2]] if False else b'X'+struct.pack('<I',0)),ws
def drop(): i=rg.randrange(len(ws)); return cut(i,b''),ws
def extra(): return raw[:-1]+b'C'+b'E',ws
def trunc(): return raw[:rg.randrange(len(raw)//2,len(raw)-1)],ws
def zero():
    i=rg.choice(X); b=bytearray(raw); a,e=N[i][1]+5,N[i][2]
    while a<e:
        k=raw[a]; L=11 if k==1 else 8+4*raw[a+3] if k==2 else 1+2*h+2+4*struct.unpack('<H',raw[a+1+2*h:a+3+2*h])[0]+4; b[a+L-4:a+L]=b'\0\0\0\0'; a+=L
    return bytes(b),ws
def otherword():                        # attach the certificate to a word with one other sign: fine only if that word is contradictory as well
    i=rg.choice(X); w=list(ws[i]); t=rg.randrange(len(w)); w[t]='-' if w[t]=='+' else '+'; z=ws[:]; z[i]=''.join(w); return raw,z
M=dict(empty_certificate=empty,certificate_of_another_word=swap,false_contradiction=fake,false_occupancy=occ,word_hidden=hide,word_skipped=drop,trailing_data=extra,truncated=trunc,zero_multipliers=zero); T=Counter(); K=Counter(); why={}
for _ in range(num):
    for k,f in M.items():
        q=f()
        if q is None or q[0]==raw and q[1]==ws: continue
        r=chk(*q); T[k]+=1
        if r.returncode: K[k]+=1; why[k]=r.stderr.decode().strip()[-60:]
for k in M: print('%-28s rejected %d of %d   %s'%(k,K[k],T[k],why.get(k,'')))
c=Counter()
for _ in range(num*3): b,z=otherword(); r=chk(b,z); c['rejected' if r.returncode else 'word contradictory by itself' if 'conf 0' not in r.stderr.decode() else 'certificate valid for it too']+=1
print('word with one other sign:',dict(c)); print('TOTAL',sum(T.values()),'rejected',sum(K.values()))
