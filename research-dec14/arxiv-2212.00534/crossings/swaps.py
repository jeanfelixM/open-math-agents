from cross import *
def event(l,p,strict):
    num=1<<(2*l)
    data=bytearray(num)
    for i in range(num):
        u=tuple(2*((i>>(2*k))&1)-1 for k in range(l))
        d=tuple(2*((i>>(2*k+1))&1)-1 for k in range(l))
        a,x,_=ports(u,p)
        b,_,y=ports(d,p)
        if strict and not p and not any(e&1 for e in b):y&=~1
        if strict and p and not any(e&(1<<(l//2)) for e in a):x&=~(1<<(l//2))
        while True:
            t=x
            for e in a+b:
                if x&e:x|=e
            if x==t:break
        data[i]=bool(x&y)
    return data
def test(l,p,strict):
    d=event(l,p,strict)
    for k in range(l+1):
        for r in range(2):
            h=k%2==p
            a=(1<<(2*k-2+r) if k>0 else 0)
            b=(1<<(2*k+r) if k<l else 0)
            if not h:a,b=b,a
            for i in range(len(d)):
                if not i&(a|b) and d[i|a]>d[i|b]:
                    print('fail',l,p,strict,k,r,i|a,i|b)
                    return
    print('ok',l,p,strict)
if __name__=='__main__':
    for l in [1,3,5,7,9]:
        for p in (0,1):
            for st in (False,True):test(l,p,st)
