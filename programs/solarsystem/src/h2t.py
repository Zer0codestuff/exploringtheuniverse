import re,sys,html
s=open(sys.argv[1]).read()
s=re.sub(r'(?s)<(script|style|nav).*?</\1>','',s)
s=re.sub(r'(?s)<math[^>]*alttext="([^"]*)".*?</math>',r' $\1$ ',s)
s=re.sub(r'(?s)<annotation.*?</annotation>','',s); s=re.sub(r'<(br|p|div|tr|h\d|li|td)[^>]*>','\n',s); s=re.sub(r'<[^>]+>','',s)
s=html.unescape(s); print(re.sub(r'\n\s*\n+','\n',s))
