"""Alias search in every local paper, the arXiv DR4 listing and the Flywheel mirror. novel.py [listing extra files]"""
import re, glob
X = {'HD 9986': ['HD 9986', 'HD9986', 'HIP 7585', 'HIP7585', 'BD+11 207', 'BD +11 207', 'TYC 624-723', '2585856120791459584', 'J01374', 'GJ 9060'],
 'GJ 371': ['HD 85488', 'HD85488', 'GJ 371', 'GJ371', 'HIP 48411', 'BD+03 2279', 'TYC 240-2143', '3847128380281953664'],
 'GJ 362': ['GJ 362', 'GJ362', 'Gl 362', 'HIP 47650', 'HIP47650', 'J09428+700', 'TYC 4386-1592', '1071195187567668480', 'LHS 2176', 'G 235-057', 'LP 037-257'],
 'GJ 10840': ['GJ 10840', 'HIP 28035', 'HIP28035', 'TYC 6499-2', '2910909931633597312', 'CD-28', 'J05554', 'J05556', 'J0555'],
 'GJ 11200': ['GJ 11200', '5694679412448070528', 'J08142', 'J0814-25'], 'GJ 4067': ['GJ 4067', '2091272352980851456'], 'GJ 11758': ['GJ 11758', '6143501502007380608']}
F = {f: re.sub(r'\s+', ' ', open(f, errors='replace').read().replace('−', '-').replace('–', '-')) for f in glob.glob('data/papers/*.txt') + glob.glob('data/papers/*.xml') + ['data/flywheel_all.md']}
print(len(F), 'files')
for k, L in X.items():
    print('==', k)
    for f, t in F.items():
        for a in L:
            for m in list(re.finditer(re.escape(a) + r'(?!\d)', t, re.I))[:1]: print('  ', f.split('/')[-1], '|', a, '|', t[max(0, m.start() - 70):m.end() + 90])
