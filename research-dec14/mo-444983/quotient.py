from check_powers import *
def signed_quot(shape,q):
    b=tuple(v+len(shape)-i for i,v in enumerate(shape,1))
    @cache
    def rec(b):
        out=[1]
        for x in b:
            if x<q or x-q in b:continue
            u=list(b);u.remove(x);u.append(x-q);u.sort(reverse=True)
            z=rec(tuple(u))
            sign=(-1)**sum(x-q<a<x for a in b)
            if len(out)==1:out.extend([0]*len(z))
            assert len(out)==len(z)+1
            for i,v in enumerate(z):out[i+1]+=sign*v
        return out
    return tuple(rec(b))
def residue(shape,p,i=1):
    q=p**i
    g=down(shape)
    d=len(shape)
    def norm(a):
        return a//p**vp(a,p)
    def red(j):
        if j>sum(shape):return 0
        base=q*p*sum(h%(q*p)==0 for h in hlist(shape))
        diff=vp(g[j],p)-vp(factorial(j),p)-vp(g[base],p)+vp(factorial(base),p)
        i=(j-base)//q
        if diff>-(q-1)//(p-1)*i:return 0
        assert diff==-(q-1)//(p-1)*i
        return norm(g[j])*norm(factorial(base))*pow(norm(factorial(j))*norm(g[base]),-1,p)%p
    base=q*p*sum(h%(q*p)==0 for h in hlist(shape))
    size=q*sum(h%q==0 for h in hlist(shape))
    return [red(a) for a in range(base,size+1,q)]

def test(N):
    from fractions import Fraction
    total=0
    for n in range(N+1):
        for shape in chars.parts(n):
            for p in (2,3,5,7,11,13,17,19,23):
                q=1
                for i in range(1,9):
                    q*=p
                    if q>n:break
                    g=signed_quot(core(shape,q*p),q)
                    f=residue(shape,p,i)
                    v=[]
                    for j,a in enumerate(g):
                        u=Fraction(a,factorial(j))
                        v.append(((-1)**(i*j)*u.numerator*pow(u.denominator,-1,p))%p)
                    assert f==v,(shape,p,q,g,f,v)
                    total+=1
        print(n,total,flush=True)
if __name__=="__main__":test(24)
