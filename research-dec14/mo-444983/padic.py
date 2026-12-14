from check import *

def hlist(shape):
    return [v-j+sum(r>=j for r in shape[i:])+1 for i,v in enumerate(shape,1) for j in range(1,v+1)]
def vp(x,p):
    k=0
    while x%p==0:
        k+=1
        x//=p
    return k
def poly(shape):
    h=prod(hlist(shape))
    g=down(shape)
    return [h*v//factorial(s) for s,v in enumerate(g)]
def test(shape,p):
    n=sum(shape)
    hooks=hlist(shape)
    pk=p
    w={}
    while pk<=n:
        w[pk]=sum(h%pk==0 for h in hooks)
        pk*=p
    d={0,n}|{pk*c for pk,c in w.items()}
    for s,A in enumerate(poly(shape)):
        expected=sum(max(0,c-s//pk) for pk,c in w.items())
        actual=vp(A,p)
        if actual<expected or s in d and actual!=expected:
            print("COUNTEREXAMPLE",shape,p,s,w,expected,actual)
            return False
    return True
if __name__=="__main__":
    for n in range(1,30):
        for s in chars.parts(n):
            for p in (2,3,5,7,11):
                if not test(s,p):exit()
        print(n)
