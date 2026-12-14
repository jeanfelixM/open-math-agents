"""Direct strict orange gap test for the two-cut counterexample."""
from fractions import Fraction

def test(upper, lower, strict):
    n = len(upper)
    assert len(lower)==n and n%2==1
    S,T=n+1,n+2
    labels=list(range(n+3))
    def join(i,j):
        a,b=labels[i],labels[j]
        for k in range(len(labels)):
            if labels[k]==a:labels[k]=b
    for word,top in ((upper,True),(lower,False)):
        h=[0]
        for s in word:h.append(h[-1]+(1 if s=='+' else -1))
        for i in range(0,n+1,2):
            if top and h[i]==min(h[:i+1]):join(i,S)
            if not top and (i or not strict) and h[i]==min(h[i:]):join(i,T)
            for j in range(i+2,n+1,2):
                if h[i]==h[j]==min(h[i:j+1]):join(i,j)
    return labels[S]==labels[T]

def block(i):return '-'*i+'+'*(3-i)
for strict in (True,False):
    pairs=[]
    print('strict',strict)
    for i in range(4):
        row=[]
        for j in range(4):
            a=test(block(i)+'+---',block(j)+'---+',strict)
            b=test('-+++'+block(i),'+++-'+block(j),strict)
            if strict:
                assert a==(i>=2 or j==0) and b==(j==2)
            row.append(f'{int(a)}{int(b)}');pairs.append((a,b))
        print(*row)
    x,y=map(sum,zip(*pairs));z=sum(a*b for a,b in pairs)
    cov=Fraction(16*z-x*y,256)
    if strict:assert cov==-Fraction(1,32)
    print(x,y,z,cov)

# Keep the exteriors fixed and average over all 64 choices on W.
from itertools import product
for strict in (True,False):
    pairs=[]
    for signs in product('+-',repeat=6):
        u,d=''.join(signs[:3]),''.join(signs[3:])
        a=test(u+'+---',d+'---+',strict)
        b=test('-+++'+u,'+++-'+d,strict)
        pairs.append((a,b))
    x,y=map(sum,zip(*pairs));z=sum(a*b for a,b in pairs)
    cov=Fraction(64*z-x*y,64**2)
    print('exterior only',strict,x,y,z,cov)
    assert cov==Fraction(-3 if strict else 3,256)
