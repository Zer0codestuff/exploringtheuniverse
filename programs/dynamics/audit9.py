import sys;sys.argv=['x','1']
exec(open('programs/dynamics/audit8.py').read().split("for n,t in((")[0])
def stk(g,sc):
  h=g[g.expected_sn.between(.5,10)&(g.error_scale<9)];e=h.lambda_error.values*(h.error_scale.values if sc else 1);G=np.linspace(0,3,301);x=G[:,None]*h['lambda'].values/e**2
  z=(np.logaddexp(x,-x)-np.log(2)-.5*G[:,None]**2/e**2).sum(1);return G[z.argmax()],len(h)
C=pd.read_csv(D+'classes.csv');ty={'OA strict':('OrbitalAlternative',1),'OA loose':('OrbitalAlternative',0),'Orbital':('Orbital',None),'Poorly':('OrbitalPoorlyConstrained',None)}
for r in C.itertuples():
  t,s=ty[r.type];p0,p1=map(float,r.P.split('-'));s0,s1=map(float,r.sig.split('-'))
  g=a[(a.solution_type==t)&(a.period_d>=p0)&(a.period_d<p1)&(a.significance>=s0)&(a.significance<s1)]
  if s is not None:g=g[g.strict==s]
  if len(g)<5:continue
  u,v=stk(g,0),stk(g,1)
  if v[0]/max(u[0],.01)<.9 or r.verdict!='sound':print(r.type,r.P,r.sig,r.verdict,'R table',r.R,'lambda plain',round(u[0],2),'scaled',round(v[0],2),'R scaled',round(r.R*v[0]/max(u[0],.01),2),v[1])
for n,q,pr in(('Orbital 400-1500 sig<10',(a.solution_type=='Orbital')&a.period_d.between(400,1500)&(a.significance<10),(400,1500)),('Orbital <100 sig<10',(a.solution_type=='Orbital')&(a.period_d<100)&(a.significance<10),(50,300)),('gold 1yr',(a.gold==1)&(a.one_year_weak==1),(330,400))):
  g=a[q&a.expected_sn.between(.5,10)];
  for SC in(False,True):print(n,len(g),'scaled' if SC else 'plain',share(g,pr,'zero',near=False) if 0 else share(g,pr,'zero'),'stack',round(stk(g,SC)[0],2))
print('median error scale',a.groupby('solution_type').error_scale.median().to_dict())
