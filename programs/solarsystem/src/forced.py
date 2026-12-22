"""Joint fits with mass columns for chosen bodies in every target that meets them. forced.py k nw NTOP -> data/solarsystem/forced/bXX.npz (format of joint/)"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import joint as Jn, glob
from joint import *
import encspec
OUT_='data/solarsystem/forced/' if encspec.NEW is encspec.SPEC else 'data/solarsystem/forced2/'
def main():
    k,nw,ntop=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); e=pd.DataFrame(np.concatenate([np.load(f) for f in sorted(glob.glob(encspec.SD+'e??.npy'))]),columns=['num','body','dv','b','t','H','nt'])
    e=e.sort_values('dv',ascending=False).groupby('body').head(ntop); want=set(e.num.astype(int)); print('targets',len(want),e.groupby('body').dv.agg(['size','max','min']).round(2).to_string(),flush=True); os.makedirs(OUT_,exist_ok=True); TT=setup(); real=np.load
    for b in range(20):
        if b%nw!=k or os.path.exists(f'{OUT_}b{b:02d}.npz'): continue
        f0=f'data/solarsystem/fit/b{b:02d}.npz'; rec=real(f0)['rec']; sub=rec[np.isin(rec[:,1],list(want))&(rec[:,3]>0)]; ids=[int(a) for a in sub[:,0]]
        Jn.OUT=OUT_; Jn.np.load=lambda f,*a,**kw: dict(rec=sub) if f==f0 else real(f,*a,**kw); ob=objects; Jn.objects=lambda q: ob(q,ids=ids); jj=joint; Jn.joint=lambda *a,**kw: jj(*a,force=encspec.SPEC,**kw)
        try: Jn.main(b,TT)
        finally: Jn.np.load=real
if __name__=='__main__': main()
