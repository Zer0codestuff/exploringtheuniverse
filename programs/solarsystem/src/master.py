"""Scheduler of all bins: joint -> repair -> census -> mass. Start detached:
  MEM=1G setsid nohup bin/capped .venv/bin/python programs/solarsystem/src/master.py >> data/solarsystem/master.log 2>&1 &
Finds running jobs by their command line (also orphans of an earlier scheduler), so it can be killed and restarted at any time.
Total number of processes: data/solarsystem/slots (default 3), at most 2 joint jobs."""
import subprocess,os,time,re,glob
D='data/solarsystem/'; OUT=dict(runbin='fit/b%02d.npz',joint='joint/b%02d.npz',repair='rep/b%02d.npz',census='census/c%02d.npz',masses='mass/m%02d.npz')
ARG=dict(runbin=lambda b:[str(b),'20'],joint=lambda b:[str(b),'20'],repair=lambda b:[str(b),'20'],census=lambda b:[str(b)],masses=lambda b:['acc',str(b)])
MEM=dict(runbin='4G',joint='5G',repair='5G',census='4G',masses='4G'); has=lambda k,b:os.path.exists(D+OUT[k]%b)
start={}
def running():
    r=set()
    for p in glob.glob('/proc/[0-9]*/cmdline'):
        try: a=open(p,'rb').read().decode().split('\0')
        except Exception: continue
        if not a[0].endswith('python'): continue
        for i,x in enumerate(a):
            m=re.search(r'solarsystem/src/(runbin|joint|repair|census|masses)\.py$',x)
            if m:
                q=a[i+2] if m[1]=='masses' and len(a)>i+2 and a[i+1]=='acc' else a[i+1] if len(a)>i+1 else ''
                if q.isdigit(): r.add((m[1],int(q)))
    return r
say=lambda *a:print(time.strftime('%H:%M'),*a,flush=True); order=(2,0,1,3,14,8,*[b for b in range(20) if b not in (0,1,2,3,8,14)]); n={}
say('scheduler up',running())
while not all(has('masses',b) and has('census',b) for b in range(20)):
    R=running(); 
    try: S=int(open(D+'slots').read())
    except Exception: S=3
    post=[];jo=[]
    for b in order:
        if not has('runbin',b): post.append(('runbin',b)); continue
        if not has('joint',b): jo.append(('joint',b)); continue
        if not has('repair',b): post.append(('repair',b)); continue
        post+=[(k,b) for k in ('census','masses') if not has(k,b)]
    jo=[k for k in jo if k not in R and n.get(k,0)<4]; post=[k for k in post if k not in R and n.get(k,0)<4]; nj=sum(k[0]=='joint' for k in R); np_=len(R)-nj; k=None
    if len(R)<S:
        if post and np_<1: k=post[0]
        elif jo and nj<2: k=jo[0]
        elif post: k=post[0]
    if k:
        n[k]=n.get(k,0)+1; lg=open(D+f'log_{k[0]}_{k[1]:02d}.txt','a'); say('start',k,'try',n[k])
        subprocess.Popen(['bin/capped','.venv/bin/python','-X','faulthandler',f'programs/solarsystem/src/{k[0]}.py',*ARG[k[0]](k[1])],env=dict(os.environ,MEM=MEM[k[0]]),stdout=lg,stderr=lg,start_new_session=True); time.sleep(15)
    time.sleep(10)
    while True:
        try:
            if os.waitpid(-1,os.WNOHANG)[0]==0: break
        except ChildProcessError: break
say('all done')
