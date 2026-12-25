"""End-to-end checked enumeration of the sign tables of 14 points in a square.
The search (search_stream, search_words) writes proofs, verify_stream checks them, glue_again glues; this driver only deals out work and compares counters.
python3 run_enumeration.py WORK --jobs N [--offset F] [--reverse] [--only enum]      a repeated start resumes
A part counts only if verify_stream exits with code 0; the list for 11 points consists of the words printed by verify_stream."""
import argparse, concurrent.futures as cf, hashlib, os, re, subprocess, sys, time
from collections import Counter
from pathlib import Path
B=Path(__file__).resolve().parent.parent/'build'; TRI,COV='20573','26452506'
ENUM={4:(382,4000,7),5:(382,3000,2),6:(382,3000,0),7:(382,1000,0),8:(382,60,0),9:(372,4,0),10:(362,1,0),11:(352,1,0)}
# Caps by hull size: twice the area of the square, and (cap of the parent) - 1 - (newly exposed vertices); derived in caps.py. No theorem about other containers is used.
# Three hull vertices: a determinant is at most 20.573, but with 8 or more points inside at least 22.5 is needed. Twelve points in convex position need more than 43.6.
CAPS={n:(mode,dict(zip(range(4,12),c))) for n,mode,c in ((12,'s14c12',(39146,)*6+(38146,37146)),(13,'s14c13',(40146,)*7+(39146,)),(14,'square14',(41146,)*8))}
T0=time.time(); say=lambda *a:print('[%6.0f s]'%(time.time()-T0),*a,flush=True)
def pipe(a,b,out,log,inp=None):
    with open(str(out)+'.tmp','wb') as o,open(str(log)+'.tmp','wb') as l,open(str(log)+'.z','wb') as z:
        p=subprocess.Popen(a,stdin=inp or subprocess.DEVNULL,stdout=subprocess.PIPE,stderr=z); q=subprocess.Popen(b,stdin=p.stdout,stdout=o,stderr=l); p.stdout.close(); rq=q.wait(); rp=p.wait()
    if rq or rp: raise SystemExit('REJECTED %s codes %d %d: %s'%(out,rp,rq,open(str(log)+'.tmp').read()[-300:]))
    os.replace(str(log)+'.tmp',log); os.replace(str(out)+'.tmp',out)
def part(W,h,i):
    cap,p,lev=ENUM[h]; o=W/'enum'/('%d-%d-of-%d'%(h,i,p))
    if not o.exists(): pipe([str(B/'search_stream'),'11',str(h),'square14-child']+([str(i),str(p)] if p>1 else []),[str(B/'verify_stream'),'tree','11',str(h),str(cap*100),TRI,COV,str(i),str(p),str(lev)],o,str(o)+'.log')
def enum(W,o):
    (W/'enum').mkdir(parents=True,exist_ok=True); T=[(h,i) for h,(c,p,l) in ENUM.items() for i in range(p)]; T.sort(key=lambda t:(t[1]*7919%ENUM[t[0]][1]/ENUM[t[0]][1],t[0])); T=T[::-1] if o.reverse else T; c=int(o.offset*len(T)); T=T[c:]+T[:c]; f=lambda t:W/'enum'/('%d-%d-of-%d'%(t[0],t[1],ENUM[t[0]][1])); n=sum(f(t).exists() for t in T); say('parts',len(T),'done',n); last=time.time()
    with cf.ThreadPoolExecutor(o.jobs) as ex:
        it=iter(T); live=set()
        while True:
            while len(live)<o.jobs:
                t=next(it,None)
                if t is None: break
                if not f(t).exists(): live.add(ex.submit(part,W,*t))
            if not live: break
            d,live=cf.wait(live,return_when=cf.FIRST_COMPLETED); [x.result() for x in d]; n+=len(d)
            if time.time()-last>60: last=time.time(); say('parts checked',n)
def collect(W):
    dst=W/'list11'; tot=Counter()
    with open(W/'list11.tmp','w') as o:
        for h,(cap,p,lev) in ENUM.items():
            pre=None; c=Counter()
            for i in range(p):
                f=W/'enum'/('%d-%d-of-%d'%(h,i,p)); l=open(str(f)+'.log').read(); m=re.fullmatch(r'tree 11 %d roots (\d+) frontier (\d+) prefix ([0-9a-f]{16}) part %d/%d level %d nodes (\d+) conf (\d+) occ (\d+) cert (\d+) open (\d+) early (\d+) upd (\d+)\n'%(h,i,p,lev),l); assert m,(f,l); k=m.group(1,2,3); assert pre in (None,k); pre=k; w=open(f).read().split(); assert len(w)==int(m.group(8)) or i>0 and lev>0; assert all(len(x)==165 for x in w); o.writelines('%d %s\n'%(h,x) for x in w); c.update(dict(zip(('nodes','contradictions','occupancy','certificates','words','early','rows'),map(int,m.group(4,5,6,7,8,9,10)))))
            say('h=%d roots %s frontier %s prefix hash %s'%(h,*pre),dict(c)); tot+=c
    say('total for 11 points',dict(tot)); os.replace(W/'list11.tmp',dst)
def sha(p): return hashlib.sha256(open(p,'rb').read()).hexdigest()
def glue(W,n,J):
    d=W/('joined%d'%n)
    if not d.exists():
        with open(W/('list%d'%(n-1)),'rb') as i,open(str(d)+'.tmp','wb') as o,open(W/('glue%d.log'%n),'wb') as l: r=subprocess.run([str(B/'glue_again'),str(n),str(J)],stdin=i,stdout=o,stderr=l).returncode
        assert r==0,open(W/('glue%d.log'%n)).read()[-300:]; os.replace(str(d)+'.tmp',d); say('second gluing',open(W/('glue%d.log'%n)).read().strip())
def words(W,n,J,size=256):
    mode,caps=CAPS[n]; dst=W/('list%d'%n); D=W/('f%d'%n); D.mkdir(exist_ok=True); by={}; skip=Counter()
    if dst.exists(): return
    for l in open(W/('joined%d'%n)):
        h,w=l.split(); h=int(h)
        if h in caps: by.setdefault(h,[]).append(w)
        else: skip[h]+=1
    def run(h,k,ws):
        o=D/('%d-%d'%(h,k))
        if not o.exists():
            f=D/('%d-%d.in'%(h,k)); f.write_text('\n'.join(ws)+'\n'); g=D/('%d-%d.cnt'%(h,k)); g.write_text('%d\n%s\n'%(len(ws),'\n'.join(ws)))
            with open(g,'rb') as i: pipe([str(B/'search_words'),mode,str(h)],[str(B/'verify_stream'),'words',str(n),str(h),str(caps[h]),TRI,COV,str(f)],o,str(o)+'.log',i)
            f.unlink(); g.unlink()
        x=o.read_text().split(); m=re.fullmatch(r'words %d %d words (\d+) conf (\d+) occ (\d+) cert (\d+) open (\d+) upd (\d+)\n'%(n,h),open(str(o)+'.log').read()); assert m and int(m[1])==len(ws) and int(m[5])==len(x) and sum(map(int,m.group(2,3,4,5)))==len(ws); it=iter(ws); assert all(q in it for q in x); return h,x,None,list(map(int,m.groups()))
    tasks=[(h,k,ws[k*size:(k+1)*size]) for h,ws in sorted(by.items()) for k in range((len(ws)+size-1)//size)]; tot={}
    with cf.ThreadPoolExecutor(J) as ex,open(str(dst)+'.tmp','w') as o:
        for h,x,_,v in ex.map(lambda t:run(*t),tasks): o.writelines('%d %s\n'%(h,q) for q in x); tot[h]=[a+b for a,b in zip(tot.get(h,[0]*6),v)]
    os.replace(str(dst)+'.tmp',dst)
    for h,v in tot.items(): say('n=%d h=%d words %d contradictions %d occupancy %d certificates %d left %d rows %d'%(n,h,*v))
    say('n=%d other hull sizes'%n,dict(skip),'left in total',sum(v[4] for v in tot.values()),'sha256',sha(dst))
if __name__=='__main__':
    a=argparse.ArgumentParser(); a.add_argument('work',type=Path); a.add_argument('--jobs',type=int,default=8); a.add_argument('--offset',type=float,default=0); a.add_argument('--reverse',action='store_true'); a.add_argument('--only',default=''); o=a.parse_args(); W=o.work; W.mkdir(parents=True,exist_ok=True)
    if not (W/'list11').exists():
        enum(W,o)
        if o.only=='enum': sys.exit(0)
        collect(W)
    for n in (12,13,14): glue(W,n,o.jobs); words(W,n,o.jobs)
    say('ENUMERATION CHECKED END TO END: words for 14 points',sum(1 for _ in open(W/'list14')))
