"""A bisection recursion for 321 avoidance with parity shift 0 or 1.

Run python3 -B count.py 38 for a small table. Integer arithmetic only.
At queue stage j, a row from a_i has color (a_i - j) mod 2.
One bit for each pending row, head first (least significant bit).
The high 1 is the sentinel, so the empty queue is 1.
"""
import sys

def flip(w):
    return w ^ ((1 << (w.bit_length()-1)) - 1)

def reversed_word(w,complement):
    h=w.bit_length()-1
    v=1
    for _ in range(h):
        v=(v<<1) | ((w^complement)&1)
        w >>= 1
    return v

def insert(D,w,w0,w1):
    a,b=D.get(w,(0,0))
    D[w]=(a+w0,b+w1)

def phases(limit,delta):
    # DP for prefixes at an event boundary. Values count two phases.
    # In phase 0 no push has occurred in the current stage.
    T={1:(1,0)}
    U={}
    middle=0
    for n in range(limit+1):
        split=0
        tick=0
        V={}
        for w,(a,b) in T.items():
            h=w.bit_length()-1
            r=reversed_word(w,delta)
            x,y=T.get(r,(0,0))
            split+=a*(x+y)+b*x
            if (h&1)==delta:
                x,y=T.get(flip(r),(0,0))
                tick+=(a+b)*(x+y)
                insert(V,flip(w),a+b,0)
            if a and h and (w&1)==delta:
                insert(U,w>>1,a,0)
            insert(U,w+(1<<h),0,a+b)
        yield split+middle,len(T)
        T,U,middle=U,V,tick

def table(N):
    for n,((a,u),(b,v)) in enumerate(zip(phases(N,0),phases(N,1))):
        assert not n%2 or b==0
        yield n,a,(a if n%2 else b),u,v

if __name__=="__main__":
    print("n\t321\t123\tqueues_0\tqueues_1")
    for row in table(int(sys.argv[1]) if len(sys.argv)>1 else 30):
        print(*row,sep='\t',flush=True)
