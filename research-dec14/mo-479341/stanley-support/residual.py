"""Read the modular output and require an explicit nonzero wedge test per remainder."""
from functools import cache
import sys

def value(h):
    rows = []
    columns = []
    bit = {}
    larger = {}
    n = sum(h)
    for k,H in enumerate(h):
        start = len(rows)
        columns.extend([k]*H)
        for j in range(1,H+1):
            b = 1 << (start+j-1)
            bit[k,j] = b
            larger[b] = (1 << (start+H)) - (b << 1)
        if h == (4,4,4) and k != 1:
            rows.extend(range(H,0,-1))
        else:
            rows.extend(range(1,H+1))

    @cache
    def parity(x,y):
        # The source word of the first factor precedes the second.
        sign = 1
        while y:
            b = y & -y
            if (larger[b] & x).bit_count() % 2:
                sign = -sign
            y -= b
        return sign

    @cache
    def interval(i,j):
        if i==j:return {0:1}
        out = {}
        for k in range(i+1,j,2):
            s,t = (i,k) if i%2==0 else (k,i)
            z = bit.get((columns[s//2],rows[t//2]),0)
            if not z:continue
            for x,v in interval(i+1,k).items():
                if x&z:continue
                a = z|x
                w = v*(parity(z,x) if s==i else parity(x,z))
                for y,u in interval(k+1,j).items():
                    if a&y:continue
                    out[a|y] = out.get(a|y,0) + w*u*parity(a,y)
        return {k:v for k,v in out.items() if v}
    ans = interval(0,2*n).get((1<<n)-1,0)
    interval.cache_clear()
    parity.cache_clear()
    return ans

def check(stream):
    lines = stream.read().splitlines()
    assert len(lines)==25
    assert lines[-2]=='checked 67820, largest order 128'
    assert lines[-1]=='nonzero 163 67409, then 167 384, then 173 4, residual 23'
    seen=set()
    for line in lines[:-2]:
        tag,*sizes=line.split()
        assert tag=='residual'
        cols=tuple(map(int,sizes))
        assert cols not in seen
        seen.add(cols)
        ans=value(cols)
        assert ans!=0,cols
        print(cols,ans)
    print("Nonzero wedge witnesses:",len(seen))

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Enable assertions")
    check(sys.stdin)
