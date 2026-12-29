"""Which DR4 tables carry a velocity column, and which columns the orbit and acceleration tables have."""
import sys; sys.path.insert(0,'.')
from gdr4 import tap
d=tap.tap("select table_name,column_name,unit from tap_schema.columns where table_name like 'gaiadr4.nss%' or (table_name like 'gaiadr4.%' and column_name like '%rv_used%')")
for t,g in d.groupby('table_name'): print(t,' '.join(g.column_name),'\n')
