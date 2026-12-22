"""PARSEC 1.2S isochrones (CMD web service), Gaia EDR3 bands, log age 10.08 and 9.7 and a metallicity grid -> data/planets/iso/parsec.dat"""
import re, sys, requests, html
B='https://stev.oapd.inaf.it/cgi-bin/cmd'
p=requests.get(B,timeout=60).text
act=re.search(r'action="([^"]+)"',p); print('action',act and act.group(1), len(p))
D={}
for m in re.finditer(r'<input([^>]*)>',p,re.I):
    a=dict((k.lower(),v) for k,v in re.findall(r'(\w+)\s*=\s*"?([^"\s>]*)"?',m.group(1))); n=a.get('name'); t=a.get('type','text').lower()
    if not n: continue
    if t in('radio','checkbox') and 'checked' not in m.group(1).lower(): continue
    D[n]=a.get('value','on')
for m in re.finditer(r'<select[^>]*name="?(\w+)"?[^>]*>(.*?)</select>',p,re.I|re.S):
    o=re.findall(r'<option([^>]*)>',m.group(2)); s=[x for x in o if 'selected' in x.lower()] or o; v=re.search(r'value="?([^"\s>]*)',s[0]); D[m.group(1)]=v.group(1) if v else ''
gaia=re.findall(r'value="?([^"\s>]*gaia[^"\s>]*)',p,re.I); print(gaia)
print({k:v for k,v in D.items()})
import json; json.dump(D,open('data/planets/iso/form.json','w'))
