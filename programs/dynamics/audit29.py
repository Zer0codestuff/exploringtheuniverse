"""Audit of waste-heat-matched-to-missing-light: the dusty star in chosen catalogues of young stars, discs, X-rays, ultraviolet, variables, spectra"""
import requests
from concurrent.futures import ThreadPoolExecutor
T=('J/ApJS/225/15','J/MNRAS/471/770','J/MNRAS/487/2522','J/MNRAS/458/3479','J/A+A/620/A172','J/ApJ/917/23','J/AJ/163/24','J/A+A/674/A21','I/358/vclassre','I/358/varisum','B/vsx/vsx','II/366/catalog','J/ApJS/249/18','V/164','V/156/dr7slrs','III/283','III/284','J/MNRAS/506/150','IX/47','IX/10A','IX/29A','II/335/galex_ais','IV/39/tic82','II/328/allwise','J/ApJ/868/43','J/MNRAS/434/671','J/AJ/153/165','J/A+A/664/A70','J/ApJ/941/104','II/125','II/297','J/ApJS/254/33','J/A+A/423/755','J/MNRAS/463/4210','II/379/smssdr4','I/355/paramp')
def q(t):
    for a in range(2):
        try:
            x=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':t,'-c':'236.96908 -1.49916','-c.rs':'25' if t[:2] in('II','IX') and t not in('II/328/allwise',) else '6','-out.max':'3','-out':'*'},timeout=60).text;break
        except Exception as e:x='#ERR '+repr(e)[:60]
    L=[l for l in x.splitlines() if l and l[0]!='#'];err='ERR' in x[:10] or '***' in x
    return t,('ERROR' if 'ERR' in x[:10] else ('nothing' if len(L)<4 else L[0][:420]+'\n      '+'\n      '.join(l[:420] for l in L[3:5])))
with ThreadPoolExecutor(4) as E:
    for t,r in E.map(q,T):print(t,':',r)
