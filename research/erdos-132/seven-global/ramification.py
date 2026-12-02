"""Small integer capacity checks for ramified residue classes at 17 points."""

from math import comb


def occupancy(p, maximum):
    def parts(n,k,lo):
        if k==1:
            if lo<=n<=maximum: yield (n,)
            return
        for size in range(lo,min(n//k,maximum)+1):
            for tail in parts(n-size,k-1,size):
                yield (size,*tail)
    return list(parts(17,p,1))


def middle_bound(s, p):
    # Each parent has at most p terminal children, all of sizes one or two.
    return sum(comb(n,2)-max(n-p,0) for n in s)


def main():
    p=5
    bounds=[(middle_bound(s,p),max(s)) for s in occupancy(p,2*p)]
    assert max(x for x,_ in bounds)==46
    assert all(largest>=7 for cap,largest in bounds if cap>=36)
    print("five-adic middle cap",max(x for x,_ in bounds))
    for p in (7,11,13,17):
        sizes=occupancy(p,17)
        if p==7:
            assert all(max(s)>=3 for s in sizes)
        else:
            assert 2*(p-1)+1>17
    # Squarefree, d = 3 mod 4, every prime divisor < 5.
    remains=[d for d in (1,3) if d%4==3]
    assert remains==[3]
    print("square classes passed to the separate ternary proof",remains)


if __name__=="__main__":
    main()
