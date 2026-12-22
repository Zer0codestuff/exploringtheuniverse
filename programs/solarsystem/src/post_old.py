"""One extra worker: repair, census and mass normal equations of every bin as soon as its joint file exists."""
import subprocess,os,time
D='data/solarsystem/'; S=[('repair',D+'rep/b%02d.npz',lambda b:['repair.py',str(b),'20']),('census',D+'census/c%02d.npz',lambda b:['census.py',str(b)]),('mass',D+'mass/m%02d.npz',lambda b:['masses.py','acc',str(b)])]
fails={}
while True:
    todo=[]
    for b in (0,2,1,*range(3,20)):
        if not os.path.exists(D+'joint/b%02d.npz'%b): continue
        for n,f,c in S:
            if not os.path.exists(f%b):
                if fails.get((n,b),0)<4: todo.append((n,b,c(b)))
                break
    if not todo:
        if all(os.path.exists(S[-1][1]%b) for b in range(20)): break
        time.sleep(30); continue
    n,b,c=todo[0]; lg=open(D+f'log_{n}_{b:02d}.txt','a'); print(time.strftime('%H:%M'),n,b,flush=True)
    r=subprocess.run(['bin/capped','.venv/bin/python','-X','faulthandler','programs/solarsystem/src/'+c[0],*c[1:]],env=dict(os.environ,MEM='4G'),stdout=lg,stderr=lg).returncode
    if r: fails[(n,b)]=fails.get((n,b),0)+1; print('failed',n,b,r,flush=True); time.sleep(20)
print('post done')
