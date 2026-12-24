import sys;sys.path.insert(0,'.')
from gdr4 import tap
import numpy as np
t=tap.tap("select table_name from tap_schema.tables where table_name like 'gaiadr4.%lens%' or table_name like 'gaiadr4.%qso%' or table_name like 'gaiadr4.%quasar%'");print(t.table_name.tolist())
for tb in [x for x in t.table_name if 'lens' in x]:
    c=tap.tap(f"select column_name from tap_schema.columns where table_name='{tb}'").column_name.tolist();print(tb,c[:30])
ids=(1371983223459206016,2784185886475192192,798048633481992832,2780924361325617920)
for n,ra,de,i in(('J1600',240.15658,34.80644,ids[0]),('J0111',17.810064,17.224607,ids[1])):
    print(n,tap.tap(f"select source_id,ra,dec,phot_g_mean_mag,distance(point({ra},{de}),point(ra,dec))*3600 as d from gaiadr4.gaia_source where contains(point(ra,dec),circle({ra},{de},{5/3600}))=1").to_string())
for tb in [x for x in t.table_name if 'lens' in x]:
    c=tap.tap(f"select column_name from tap_schema.columns where table_name='{tb}'").column_name.tolist()
    k=[x for x in c if 'source_id' in x]
    if not k: 
        print(tb,'no source id');continue
    try:print(tb,tap.tap(f"select * from {tb} where {k[0]} in ({','.join(map(str,ids))})").T.to_string()[:3000])
    except Exception as e:print(tb,str(e)[-200:])
