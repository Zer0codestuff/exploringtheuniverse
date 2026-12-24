"""Is a grown orbit in the MPC file of the day? PLACES of every numbered and unnumbered orbit (one-opposition ones included) seen from the Earth at three dates close to the epoch of the file (two-body motion is then good to arcseconds), against the fully integrated orbit; and are its tracklets still in the isolated tracklet file of the day (a tracklet that left the file has been identified)?
unk_known.py MPCORB.DAT.gz itf.txt.gz ORBIT.json..   -> data/solarsystem/unk/known.csv"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,gzip,subprocess,unk_link as L,unk_mpccheck as MC; D=L.D; Q=L.Q
def unpack(s): 
    c='0123456789ABCDEFGHIJKLMNOPQRSTUV'; from datetime import datetime as dt
    return (dt(c.index(s[0])*100+int(s[1:3]),c.index(s[3]),c.index(s[4]))-dt(2010,1,1)).days*1.
def mpc(f):
    R=[]; head=True
    for l in gzip.open(f,'rt',errors='replace'):
        if head: head=not l.startswith('-----'); continue
        if len(l)<195: continue
        try: R.append((l[166:194].strip(),l[8:13],l[20:25],l[26:35],l[37:46],l[48:57],l[59:68],l[70:79],l[92:103],l[123:126],l[127:136]))
        except Exception: pass
    m=pd.DataFrame(R,columns='name H ep M w node i e a nopp arc'.split()); m['ep']=m.ep.map({k:unpack(k) for k in m.ep.unique()})
    for c in ('H','M','w','node','i','e','a','nopp'): m[c]=pd.to_numeric(m[c],errors='coerce')
    return m[(m.a>0)&(m.e<1)].reset_index(drop=True)
if __name__=='__main__':
    m=mpc(sys.argv[1]); T=m.ep.mode()[0]; print(len(m),'orbits, main epoch',T,'on it %.3f'%(m.ep==T).mean(),'one opposition',(m.nopp==1).sum(),flush=True); itf=subprocess.run(['bash','-c',f"zcat {sys.argv[2]} | cut -c6-12 | sort -u"],capture_output=True,text=True).stdout.split(); itf=set(itf); print(len(itf),'tracklet names'); dates=(T-60,T,T+60); PL=[MC.places(m,t)[0] for t in dates]; out=[]
    items=[]
    for f in sys.argv[3:]: q=json.load(open(f)); items+=[(x['id'],x) for x in q] if isinstance(q,list) else [(f,q)]
    for f,q in items:
        y,t0=np.array(q['y']),q['t0']; C=np.array(q['C']); s=dict(y=y,t0=t0,C=C); o=np.array([Q.planets(t)[3] for t in dates]); u,J,r=L.predict(s,np.array(dates),o); sg=np.sqrt(np.einsum('njk,jl,nlk->n',J,C,J))*L.AS
        sep=np.degrees(np.array([np.linalg.norm(PL[k]-u[k],axis=1) for k in range(3)])); mx=sep.max(0); j=np.argsort(mx)[:3]
        a=q.get('acc') or []; nm=sorted({(z if isinstance(z,str) else z[0]).split(':')[0] for z in a if not str(z).startswith('G-')}|({q['start'].split(':')[0]} if 'start' in q else set())); left=[n for n in nm if n not in itf]
        print(f.split('/')[-1],'own error %.1f" | nearest on all three dates:'%sg.max(),'; '.join(f"{m.name[k]} {mx[k]:.3f} deg (H {m.H[k]}, {int(m.nopp[k])} opp, {m.arc[k].strip()})" for k in j),'| tracklets',len(nm),'left the file:',left,flush=True); out.append(dict(orbit=f.split('/')[-1],err=sg.max(),near=m.name[j[0]],deg=mx[j[0]],H=m.H[j[0]],nopp=m.nopp[j[0]],ntrk=len(nm),left=' '.join(left)))
    pd.DataFrame(out).to_csv(D+'known.csv',index=False)
