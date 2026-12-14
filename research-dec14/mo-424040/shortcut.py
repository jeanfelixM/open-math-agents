from collections import defaultdict, Counter
from itertools import permutations
def nf(w):
    while "1100" in w:w=w.replace("1100","0011")
    return w
def key(w):
    return tuple(tuple(i%2 for i,c in enumerate(w) if c==a) for a in "01")
def prefix(w):return [w[:i].count("1") for i in range(len(w)+1)]
def le(w,v):
    return all(x<=y for x,y in zip(prefix(w),prefix(v))) and all(i<j for i,j in zip([i for i,c in enumerate(v) if c=="1"],[i for i,c in enumerate(w) if c=="1"]))
def main():
 for n in range(1,21):
    D=defaultdict(set)
    rows=defaultdict(list)
    for i in range(2**n):
        w=bin(i)[2:].zfill(n)
        k=key(w)
        a=nf(w)
        D[k].add(a)
        if n<=13:rows[k].append(w)
    print(n,len(D),sum(map(len,D.values())),max(map(len,D.values())),sum(le(v,w) for row in rows.values() for w in row for v in row),flush=True)
    b=next((k for k in D if len(D[k])>1),None)
    if b is not None:
        print(b,D[b]);break
if __name__=="__main__":main()
