"""List compatible anchored sets, including their common new labels."""
from itertools import combinations, permutations
from collections import Counter

from regular7 import build, masks


def collect(ar, core, old, points, size):
    pool=sorted((w, {ar.dist(w,a) for a in core}-old) for w in points)
    cap=8-len(old)
    pool=[(w,e) for w,e in pool if len(e)<=cap]
    def rec(used, palette, remaining):
        if len(used)==size:
            yield used, palette
            return
        for i,(w,e) in enumerate(remaining):
            if len(remaining)-i<size-len(used): break
            more=palette|e|({ar.dist(w,v) for v in used}-old)
            if len(more)<=cap:
                nxt=[(v,e) for v,e in remaining[i+1:]
                     if len(more|e|({ar.dist(w,v)}-old))<=cap]
                yield from rec(used+(w,),more,nxt)
    yield from rec((),set(),pool)


def arbitrary_frees(m,ar,sites,core_indices,old,axes,records,cap,count):
    p=ar.p
    core=[sites[i] for i in core_indices]
    sym=[(t,j) for t in (1,-1) for j in range(m)
         if {(t*i+j)%m for i in core_indices}==set(core_indices)]
    def canon(group):
        return min(tuple(sorted((ar.scale(q[::t][0],sites[j][0]),ar.scale(q[::t][1],sites[j][1]))
                              for q in group)) for t,j in sym)
    representatives={canon(q):S for q,S in records}
    for group in representatives:
        S={ar.dist(x,y) for x,y in combinations(core+list(group),2)}-old
        assert len(S)>=4 and all(l not in old for l in S)
        choices=set()
        for u,v,proj in axes:
            U={proj[i] for i in core_indices}
            if len(U)>cap: continue
            # At most cap-|U| members of S can be absent from the free palette.
            upto=cap-len(U)+2
            assert upto<=len(S)
            for e,f in combinations(sorted(S)[:upto],2):
                for a,b in permutations(U,2):
                    r=ar.scale(ar.sub(f,e),pow((a-b)%p,-1,p))
                    w=ar.scale(r,u),ar.scale(r,v)
                    F={ar.dist(w,c) for c in core}
                    if len(F&S)<len(S)-(cap-len(U)): continue
                    labels=(S|F|{ar.dist(w,c) for c in group})-old
                    if len(labels)<=cap: choices.add(w)
        for extra in combinations(choices,count):
            # In the unresolved branch the free pins lie on one common ring.
            if len({ar.mul(*w) for w in extra})!=1: continue
            palette={ar.dist(a,b) for a,b in combinations(core+list(group)+list(extra),2)}
            if len(palette)<=8:
                yield group,extra


if __name__=='__main__':
    for m in (7,8,9,12):
        shapes=masks(m)
        ar,sites,chord,base,axes=build(m,min(b.bit_count() for _,b in shapes))
        for ix,b in shapes:
            core=[sites[i] for i in ix]
            old={ar.dist(u,v) for u,v in combinations(core,2)}
            for size in {7:(2,3),8:(4,),9:(3,4),12:(5,)}[m]:
                rows=list(collect(ar,core,old,base,size))
                if not rows: continue
                print(m,ix,size,Counter(len(e) for _,e in rows),flush=True)
                if m<12:
                    hits=list(arbitrary_frees(m,ar,sites,ix,old,axes,rows,8-len(old),4-size if m==7 else 1))
                    print('arbitrary free completions',len(hits),flush=True)
                    if m==7 and size==2:
                        # Every survivor identifies both free pins with the
                        # two anchors. The small-height argument excludes it.
                        assert len(hits)==63 and all(set(q)==set(w) for q,w in hits)
                    else: assert not hits
                else: print('pinned modular lift',rows[0][0],flush=True)
