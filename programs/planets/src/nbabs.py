"""Joint fit of TIC 140659978 with the corrected absolute eclipse times, from the stored best solutions with ecosw shifted"""
import sys; sys.argv=sys.argv[:1]; sys.path.insert(0,'programs/planets/src'); from nbjoint import *
L=json.load(open('programs/planets/out/nbjoint.json'))
def go(q): q=list(q); q[5]+=.0012; q[8]+=.1; return fit(q)
if __name__=='__main__':
    with Pool(3) as p: R=sorted(x for x in p.map(go,[q for c,q in L[:24]]) if x)
    json.dump(R,open('programs/planets/out/nbjoint_abs.json','w'))
    for T in (L,R):
        for c,q in T[:4]: r=rj(np.array(q)); n=len(tp)+len(ts); i=np.radians(q[9]); print('%.1f = %.1f + %.1f'%(c,(r[:n]**2).sum(),(r[n:]**2).sum()),'m %.2f P %.1f e %.3f tp %.1f ecosw_in %.5f esinw_in %.4f i3 %.1f dO %.1f tilt %.1f'%(q[0]*1047.6,q[1],np.hypot(q[2],q[3]),q[4],q[5],q[6],q[9],q[10]*100,np.degrees(np.arccos(np.sin(i)*np.cos(q[10])))))
        print()
