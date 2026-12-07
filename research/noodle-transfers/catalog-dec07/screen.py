"""Screen the four catalog shards at commit 5027f0e2f930e8f7a5111b2d5fcc35faec28a03e.

Pass the common path/filename prefix for the downloaded shards as argv[1].
Print one tab-delimited line per matched ID, with title and matching method groups.
"""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import unicodedata

SHARDS = {
    'catalog.json': 'c7302b2a3c6110f884b380a4d9b26743a9e88dd47e6b8e3829fd575f4083e015',
    'extra.json': 'e48871bb7f1b00596561f85b02328f17b5991562b57fbbd0fe9cc932d7a56a0a',
    'extra2.json': '3cc27dfb3b289d7e5c9134dc07587d192578e73e7d4818effad85d75d97a1923',
    'extra3.json.gz': '4e11e7ac496237d2d45725701ddd92ea9cf95a5b8938934182d0796018724a84',
}
TERMS = {
    'arches': r'\b(meandr(ic|ical)|meanders?|non[- ]?crossing|non[- ]?intersecting (arcs?|chords?)|chord diagrams?|link patterns?|infinite noodles?|temperley[ -]lieb)\b',
    'dyck': r'\b(dyck|catalan|parenthes(e[sz]|ization|isation)|balanced (brackets?|parentheses|words?)|motzkin|narayana|lukasiewicz|ballot|plane trees?|fringe subtrees?)\b',
    'walk': r'\b(random[- ]walks?|random[- ]walk|bernoulli walks?|simple symmetric walks?|lattice paths?|random bridges?|walk bridges?)\b',
    'passage': r'\b(first[- ]passage|hitting times?|ladder (epochs?|heights?|times?)|first[- ]return|return times?|occup(ation|ancy) times?|sojourn times?|excursions?|regenerative|renewal (process|sequence|theorem)|reflection principle|ruin probabilit(y|ies))\b',
    'restriction': r'\b(bridge|nonnegative (paths?|walks?)|half[- ]line|non[- ]negative (paths?|walks?)|positive (paths?|walks?)|conditioned (walks?|random walks?)|ballot numbers?)\b',
    'gram': r'\b(schur[- ]positiv(e|ity)|gram determinant|chromatic join|meander determinant|mixed discriminant|circulant random walk)\b',
}
METHODS = {k: re.compile(v, re.I) for k,v in TERMS.items()}

def normalized(t):
    return ''.join(c for c in unicodedata.normalize('NFKD', t) if not unicodedata.combining(c)).replace('–','-').replace('’',"'")

def read_catalog(prefix):
    catalog = {}
    total = 0
    for name, checksum in SHARDS.items():
        raw = Path(prefix+name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != checksum:
            raise ValueError(f'Unexpected revision of {name}')
        data = json.loads(gzip.decompress(raw) if name.endswith('.gz') else raw)
        for rec in data.get('problems',data.get('rows')):
            if isinstance(rec, dict):
                key,title = rec['id'],rec['title']
                t = ' '.join([rec.get('statement',''),rec.get('lean',''),*rec.get('tags',[])])
            elif name == 'extra2.json':
                key,title = rec[:2]
                t = rec[4]+' '+' '.join(str(x) for x in rec[9])
            else:
                key,title = 'mo-'+str(rec[0]),rec[1]
                t = rec[9]+' '+' '.join(rec[3])
            if key in catalog:
                catalog[key] = (title,catalog[key][1]+' '+t)
            else:
                catalog[key] = (title,t)
            total += 1
    return catalog,total

def main(prefix):
    catalog,total = read_catalog(prefix)
    matches = []
    for key,(title,excerpt) in catalog.items():
        title_methods = {m for m,p in METHODS.items() if p.search(normalized(title))}
        body = normalized(excerpt)
        methods = title_methods | {m for m,p in METHODS.items() if p.search(body)}
        if not methods: continue
        score = 2*len(title_methods)+len(methods)
        matches.append((score,key,title,','.join(sorted(methods))))
    print(f'{total} input records, {len(catalog)} distinct IDs, {len(matches)} matched IDs',file=sys.stderr)
    for score,key,title,names in sorted(matches,key=lambda r:(-r[0],r[1])):
        print(score,key,' '.join(title.split()),names,sep='\t')

if __name__ == '__main__':
    main(sys.argv[1])
