import sys, re, glob, requests; sys.path.insert(0, '.'); import pandas as pd
S = dict(hd9986=2585856120791459584, gj371=3847128380281953664, gj362=1071195187567668480, gj10840=2910909931633597312, gj11200=5694679412448070528, gj10366=4725889546721486976, gj140b=62948174562535808, gj10891=2886405528302243584, gj11049=2928420272788743296, gj4067=2091272352980851456)
X = dict(hd9986=['HD 9986', 'HD9986', 'HIP 7585', 'BD+11 212', 'TIC 422478973'], gj371=['GJ 371', 'Gl 371', 'HIP 48411', 'BD-', 'LHS 2193'][:3], gj362=['GJ 362', 'Gl 362', 'HIP 47650', 'J09428+700', 'GJ 360'], gj10840=['GJ 10840', 'HIP 28035', 'LHS 1805'][:2], gj11200=['GJ 11200'], gj10366=['GJ 10366'], gj140b=['GJ 140 B', 'GJ 140', 'Gl 140'], gj10891=['GJ 10891'], gj11049=['GJ 11049'], gj4067=['GJ 4067'])
X = {k: [str(S[k])] + v for k, v in X.items()}
F = {f: re.sub(r'\s+', ' ', open(f, errors='replace').read()) for f in glob.glob('data/papers/*.txt') + ['data/papers/arxiv_dr4_listing.xml', 'data/flywheel_all.md']}
for k, s in S.items():
    A = []
    ids = X[k] or [str(s)] + [re.sub(r'\s+', ' ', a) for a in A if re.match(r'(HD|HIP|GJ|Gl|G |LP|LHS|LTT|L |BD|CD|TIC|2MASS|NAME|TYC|Wolf|Ross|LSPM|PM|UCAC|\*)', a)]; print(f'== {k}:', '; '.join(ids)[:400])
    for f, t in F.items():
        for a in ids:
            for m in list(re.finditer(re.escape(a.replace('2MASS ', '')) + r'(?!\d)', t))[:2]: print('  ', f.split('/')[-1], '|', a, '|', t[max(0, m.start() - 110):m.end() + 130])
