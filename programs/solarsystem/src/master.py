"""Pool of 3 capped jobs: first pass (runbin) and joint pass (joint) per bin, restarts failures. Safe to restart at any time (done bins are skipped).
Set the number of slots in data/solarsystem/slots (default 3)."""
import subprocess,os,time,sys
F=lambda b:f'data/solarsystem/fit/b{b:02d}.npz'; J=lambda b:f'data/solarsystem/joint/b{b:02d}.npz'
run={}; fails={}
def slots():
    try: return int(open('data/solarsystem/slots').read())
    except Exception: return 3
while not all(os.path.exists(J(b)) for b in range(20)):
    for k,p in list(run.items()):
        if p.poll() is not None:
            del run[k]
            if p.returncode: fails[k]=fails.get(k,0)+1; print(time.strftime('%H:%M'),'failed',k,p.returncode,flush=True)
    ext=subprocess.run("pgrep -fc 'keep.sh data/solarsystem/run_'",shell=True,capture_output=True,text=True).stdout.strip(); ext=int(ext or 0)
    ready=[('joint',b) for b in (0,2,1,3,5,*range(4,20)) if os.path.exists(F(b)) and not os.path.exists(J(b)) and ('joint',b) not in run]
    first=[('runbin',b) for b in range(20) if not os.path.exists(F(b)) and ('runbin',b) not in run]
    nj=sum(k[0]=='joint' for k in run); q=(ready[:1] if nj<1 else [])+first+ready; q=[k for k in dict.fromkeys(q) if fails.get(k,0)<6]
    while len(run)+(ext if ext else 0)<slots() and q:
        k=q.pop(0); lg=open(f'data/solarsystem/log_{k[0]}_{k[1]:02d}.txt','a'); env=dict(os.environ,MEM='4G'); print(time.strftime('%H:%M'),'start',k,flush=True)
        run[k]=subprocess.Popen(['bin/capped','.venv/bin/python','-X','faulthandler',f'programs/solarsystem/src/{k[0]}.py',str(k[1]),'20'],env=env,stdout=lg,stderr=lg)
    time.sleep(10)
print('all done')
