"""Verify event DP outputs with direct permutations and published data."""
from pathlib import Path
from itertools import permutations
from sys import argv
from count import table
from math import factorial
from hashlib import sha256
from csv import DictReader

here=Path(__file__).parent
def readfile(path):
    with open(path) as f:
        return [tuple(map(int,r.values())) for r in DictReader(f,delimiter='\t')]

def brute(n):
    count_a=count_b=0
    for even in permutations(range(0,n,2)):
        for odd in permutations(range(1,n,2)):
            p=[None]*n
            p[::2],p[1::2]=even,odd
            inc=dec=False
            for i in range(1,n-1):
                if min(p[:i])<p[i]<max(p[i+1:]): inc=True
                if max(p[:i])>p[i]>min(p[i+1:]): dec=True
                if inc and dec:break
            count_a+=not dec
            count_b+=not inc
    return count_a,count_b

def main():
    raw=readfile(here/'raw.tsv')
    T={(n,d):(a,u) for n,d,a,u in raw}
    top=max(n for n,_,_,_ in raw)
    exact=[]
    for n in range(top+1):
        a,u=T[n,0]; b,v=T[n,1]
        assert n%2==0 or not b
        exact.append((n,a,a if n%2 else b,u,v))
    for n in range(13):
        assert brute(n)==exact[n][1:3]
    print('Direct permutation checks through n=12',sum(factorial(n//2)*factorial((n+1)//2) for n in range(13)))
    assert exact[:43]==readfile(here/'small.tsv')==list(table(42))
    print('Independent Python re-evaluation of queue counts through 42 passed.')
    for j,path in enumerate(argv[1:],1):
        terms=[]
        for line in Path(path).read_text().splitlines():
            if line.strip() and not line.startswith('#'):
                n,v=map(int,line.split())
                assert v==exact[n][j]
                terms.append(n)
        assert terms==list(range(51 if j==1 else 43))
        print('Published table',j,'verified through',terms[-1],sha256(Path(path).read_bytes()).hexdigest())
    # Upper bound in the paper. All comparisons are over the integers.
    a=[row[1] for row in exact]
    I=[0]
    B=[1]
    for n in range(1,len(a)):
        I.append(a[n]-sum(a[n-j]*I[j] for j in range(1,n)))
        B.append(2*sum(I[n-j]*B[j] for j in range(n)))
        assert min(I)>=0
    assert top==54 and B[54]==120218150691568804656
    assert (top+1)*B[top]*1000**top<2536**top
    print('B_54',B[54], 'upper bound 2536/1000 passed')
    print('n\t321\t123')
    for n,a,b,_,_ in exact[43:]:
        print(n,a,b,sep='\t')

if __name__=="__main__":main()
