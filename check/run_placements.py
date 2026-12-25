"""Last stage: the search (search_placements) writes proofs, verify_placements accepts them; windows.py builds the windows of the arrangement.
python3 check/run_placements.py LIST14 ARRANGEMENT.json R WORK --jobs N [--slice 0,1/3] [--block 4]      a repeated start resumes"""
import argparse, concurrent.futures as cf, os, re, subprocess, sys, time
from math import comb
from pathlib import Path
B=Path(__file__).resolve().parent.parent/'build'; a=argparse.ArgumentParser(); a.add_argument('words',type=Path); a.add_argument('root'); a.add_argument('radius'); a.add_argument('work',type=Path); a.add_argument('--jobs',type=int,default=8); a.add_argument('--slice',default='0/1'); a.add_argument('--block',type=int,default=4); o=a.parse_args(); k0,K=o.slice.split('/'); k0=set(map(int,k0.split(','))); K=int(K); o.work.mkdir(parents=True,exist_ok=True)
subprocess.run([sys.executable,str(Path(__file__).resolve().parent/'windows.py'),o.root,o.radius,str(o.work/'rekord'),str(o.work/'okna')],check=True); rec=(o.work/'rekord').read_text().strip(); win=(o.work/'okna').read_text().split(); TH=2**40*48607959241//10**12; exp=lambda h:h*(comb(h+1,3)-2*h+3)
def run(k,h,ws):
    f=o.work/('%d-%07d'%(h,k))
    if not f.exists():
        if k%K not in k0: return h,None
        i=o.work/('%d-%07d.in'%(h,k)); w=o.work/('%d-%07d.w'%(h,k)); i.write_text(' '.join(map(str,(h,len(ws),rec,*win)))+'\n'+'\n'.join(ws)+'\n'); w.write_text('\n'.join(ws)+'\n')
        with open(i,'rb') as fi:
            p=subprocess.Popen([str(B/'search_placements'),'14'],stdin=fi,stdout=subprocess.PIPE,stderr=subprocess.PIPE); q=subprocess.Popen([str(B/'verify_placements'),str(h),str(TH),str(w),rec,str(o.work/'okna')],stdin=p.stdout,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE); p.stdout.close(); e=q.communicate()[1].decode(); s=p.stderr.read().decode(); rp=p.wait()
        if rp or q.returncode: (o.work/('NOT_CLOSED-%d-%07d'%(h,k))).write_text(s+e); print('NOT CLOSED',h,k,rp,q.returncode,s[-200:],e[-300:],flush=True); return h,None
        t=f.with_name(f.name+'.tmp'); t.write_text(s.strip().splitlines()[-1]+'\n'+e); os.replace(t,f); i.unlink(); w.unlink()
    s,e=f.read_text().splitlines(); v=list(map(int,s.split())); m=re.fullmatch(r'placements h=(\d+) threshold (\d+) words (\d+) placements (\d+) nodes (\d+) triple (\d+) product (\d+) combination (\d+) window (\d+) empty (\d+) depth (\d+) records (\d+)',e); z=list(map(int,m.groups()))
    assert v[0]==z[0]==h and v[1]==z[1]==TH and v[2]==z[2]==len(ws) and v[3]==z[3]==exp(h)*len(ws) and v[4]==z[4] and v[7]==z[8] and v[5]+v[6]==z[5]+z[6]+z[7]+z[9]; return h,z[2:]      # what the search counts as linear is split here into combinations and empty regions
def blocks():
    cur=None; buf=[]; k=0
    for l in open(o.words):
        h,w=l.split(); h=int(h)
        if h!=cur or len(buf)==o.block:
            if buf: yield k,cur,buf; k+=1
            cur,buf=h,[]
        buf.append(w)
    if buf: yield k,cur,buf
t0=last=time.time(); tot={}; lack=n=0
with cf.ThreadPoolExecutor(o.jobs) as ex:
    for h,v in ex.map(lambda b:run(*b),list(blocks())):
        if v is None: lack+=1; continue
        n+=v[0]; q=tot.get(h,[0]*10); tot[h]=[x+y for x,y in zip(q[:8],v[:8])]+[max(q[8],v[8]),q[9]+v[9]]
        if time.time()-last>60: last=time.time(); print('[%6.0f s] words %d nodes %d'%(time.time()-t0,n,sum(x[2] for x in tot.values())),flush=True)
for h,x in sorted(tot.items()): print('h=%d words %d placements %d nodes %d: triple %d product %d combination %d window %d empty %d depth %d records %d'%(h,*x))
print('blocks missing or not closed',lack) if lack else print('ALL WORDS CLOSED AND CHECKED, only the windows of the arrangement remain' if tot.get(8,[0]*10)[6] else 'DONE, BUT THE ARRANGEMENT DID NOT APPEAR')
