"""Corruption of the proofs of the last stage (square): every corrupted copy must be rejected.
python3 corrupt_placements.py WORD_FILE(lines "h word", the first is taken) WORK(folder with rekord and okna, made by run_placements.py) COUNT SEED      run from the package root"""
import random, struct, subprocess, sys, tempfile
from collections import Counter
from pathlib import Path
B=Path(__file__).resolve().parent.parent/'build'; h,w=open(sys.argv[1]).readline().split(); h=int(h); D=Path(sys.argv[2]); num=int(sys.argv[3]); rg=random.Random(int(sys.argv[4])); rec=(D/'rekord').read_text().strip(); win=(D/'okna').read_text().split(); TH=2**40*48607959241//10**12; d=Path(tempfile.mkdtemp(prefix='corrupt-')); (d/'w').write_text(w+'\n')
raw=subprocess.run([str(B/'search_placements'),'14'],input=(' '.join(map(str,(h,1,rec,*win)))+'\n'+w+'\n').encode(),stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,check=True).stdout
def chk(b,words=None,W=TH):
    f=d/'w'
    if words: f=d/'w2'; f.write_text(words)
    return subprocess.run([str(B/'verify_placements'),str(h),str(W),str(f),rec,str(D/'okna')],input=b,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
r=chk(raw); assert r.returncode==0,r.stderr.decode(); print('original accepted,',len(raw),'bytes:',r.stderr.decode().strip()); O=[]; p=0
while p<len(raw):
    c=raw[p:p+1]; L={b'W':1,b'p':5,b'Z':1,b'D':5,b'r':2,b'P':10,b'Y':4,b'X':3,b'v':1,b'N':2,b'S':7,b'E':1}.get(c)
    if c==b'T': f=raw[p+4]; L=5+4*((f>>2&1)+(f>>3&1))
    elif c==b'K': L=3+10*struct.unpack('<H',raw[p+1:p+3])[0]
    elif c==b'V': L=9+10*struct.unpack('<H',raw[p+7:p+9])[0]
    O.append((c,p,p+L)); p+=L
by={}
for i,x in enumerate(O): by.setdefault(x[0],[]).append(i)
print('records',{k.decode():len(v) for k,v in by.items()}); cut=lambda a,b,z=b'':raw[:a]+z+raw[b:]; pick=lambda k:O[rg.choice(by[k])] if k in by else None
def m_place():
    i=rg.choice(range(len(by[b'p']))); a=O[by[b'p'][i]][1]; b=O[by[b'p'][i+1]][1] if i+1<len(by[b'p']) else len(raw)-1; return cut(a,b)
def m_T():
    x=pick(b'T'); f=raw[x[1]+4]; low=f>>2&1; v=struct.unpack('<i',raw[x[1]+5:x[1]+9])[0]; return cut(x[1]+5,x[1]+9,struct.pack('<i',v+(1 if low else -1)*rg.choice([20000,60000])))
def m_V():
    x=pick(b'V')
    if not x: return None
    up=raw[x[1]+2]; v=struct.unpack('<i',raw[x[1]+3:x[1]+7])[0]; return cut(x[1]+3,x[1]+7,struct.pack('<i',v-(1 if up else -1)*rg.choice([2,50,2000])))
def m_P():
    x=pick(b'P')
    if not x: return None
    low=raw[x[1]+5]>>2&1; v=struct.unpack('<i',raw[x[1]+6:x[1]+10])[0]; return cut(x[1]+6,x[1]+10,struct.pack('<i',v+(1 if low else -1)*rg.choice([2,50,2000])))
def m_K0():
    x=pick(b'K'); return x and cut(x[1],x[2],b'K\0\0')
def m_K1():
    x=pick(b'K')
    if not x: return None
    n=(x[2]-x[1]-3)//10; b=bytearray(raw[x[1]:x[2]]); j=max(range(n),key=lambda j:struct.unpack('<Q',b[5+10*j:13+10*j])[0]); b[5+10*j:13+10*j]=struct.pack('<Q',0); return cut(x[1],x[2],bytes(b))
def m_X():                                           # the same triple in the opposite order
    x=pick(b'X'); s=struct.unpack('<H',raw[x[1]+1:x[1]+3])[0]; return cut(x[1]+1,x[1]+3,struct.pack('<H',s&15|(s>>8&15)<<4|(s>>4&15)<<8))
def m_Etooearly():
    x=pick(b'S'); return x and cut(x[1],x[2],b'E')
def m_Kfake(): x=pick(b'S'); return x and cut(x[1],x[2],b'X'+struct.pack('<H',0|1<<4|2<<8))
def m_N(): x=pick(b'S'); return x and cut(x[1],x[2],b'N\0')
def m_D():
    x=pick(b'D')
    if not x: return None
    b=bytearray(raw[x[1]:x[2]]); b[2],b[3]=b[3],b[2]; return cut(x[1],x[2],bytes(b))
def m_trunc(): return raw[:rg.randrange(len(raw)//2,len(raw)-1)]
def m_extra(): return raw+b'Z'
def m_half():                                        # drop the second half of a split
    s=rg.choice(by.get(b'S') or [0])
    if s==0: return None
    def skip(i):
        while O[i][0] not in (b'S',b'K',b'X',b'Y',b'N',b'E'): i+=1
        if O[i][0]!=b'S': return i+1
        return skip(skip(i+1))
    a=skip(s+1); b=skip(a); return cut(O[a][1],O[b][1]) 
M=dict(placement_missing=m_place,triple_cuts_more=m_T,combination_cuts_more=m_V,product_cuts_more=m_P,empty_combination=m_K0,main_multiplier_removed=m_K1,triple_reversed=m_X,empty_too_early=m_Etooearly,false_triple=m_Kfake,false_window=m_N,order_reversed=m_D,second_half_missing=m_half,truncated=m_trunc,trailing_data=m_extra); T=Counter(); K=Counter(); why={}; acc=[]
sys.setrecursionlimit(100000)
for _ in range(num):
    for k,f in M.items():
        b=f()
        if b is None or b==raw: continue
        r=chk(b); T[k]+=1
        if r.returncode: K[k]+=1; why.setdefault(k,Counter())[r.stderr.decode().split(' (')[0][12:]]+=1
        else: acc.append(k)
r=chk(raw,W=TH*99//100); print('threshold lower by 1 % (more has to be proved):','rejected' if r.returncode else 'ACCEPTED')
i=rg.randrange(364); z=w[:i]+('-' if w[i]=='+' else '+')+w[i+1:]; r=chk(raw,z+'\n'); print('word with one other sign:','rejected' if r.returncode else 'ACCEPTED')
for k in M: print('%-28s rejected %d of %d   %s'%(k,K[k],T[k],dict(why[k].most_common(2)) if k in why else ''))
print('TOTAL',sum(T.values()),'rejected',sum(K.values()),'accepted',dict(Counter(acc)))
