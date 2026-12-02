"""Algebraic checks for nine sites in two pentagons or three triangles."""

from itertools import combinations, permutations
from math import prod
from sympy import QQ
from sympy.polys.rings import ring


def check(order, cosets, misses):
    field=QQ.cyclotomic_field(order)
    R,z=ring('z',field)
    zeta=field.unit
    degree=max(max(abs(i) for i in cosets),max(cosets)-min(cosets))
    def cosine(i,j):
        return z**(degree+i)*zeta**(j%order)+z**(degree-i)*zeta**((-j)%order)
    phases=[(i,j) for i in cosets for j in range(order)]
    labels=list(dict.fromkeys(2*z**degree-cosine(i-k,j-l)
                                for (i,j),(k,l) in combinations(phases,2)))
    U=list(dict.fromkeys(cosine(i,j) for i,j in phases))
    assert len(labels)==7
    hits=0
    survivors=[]
    for i,j in combinations(range(misses+2),2):
        D=U[i]-U[j]
        for a,b in permutations(labels,2):
            N=b-a
            if N in (D,-D): continue
            F=(N*N+D*D)*z**degree-N*D*U[i]-a*D*D
            G=lambda h: [(v-a)*D-N*(U[i]-U[h]) for v in labels]
            remaining=[h for h in range(len(U)) if h not in (i,j)]
            if not F:
                # All but at most misses of the remaining projections must hit.
                pin=[prod(G(h)) for h in remaining]
                nontrivial=[p for p in pin if p]
                assert len(nontrivial)>misses, ('generic branch',order,cosets,i,j)
                F=prod(nontrivial[:misses+1])
            f=F.exquo(F.gcd(F.diff(z))).monic()
            # Remove exact values that collapse distinct old or pin labels.
            bad=z*N*D*(N-D)*(N+D)
            for h,k in combinations(range(len(U)),2):
                badpart=U[h]-U[k]
                f=f.exquo(f.gcd(badpart))
                if f.degree()<1: break
            for v,w in combinations(labels,2):
                if f.degree()<1: break
                f=f.exquo(f.gcd(v-w))
            f=f.exquo(f.gcd(bad))
            if f.degree()<1: continue
            hits+=1
            states=[(f,0)]
            for h in remaining:
                updated=[]
                for cur,lost in states:
                    rem=R.one
                    for eq in G(h): rem=rem*(eq%cur)%cur
                    yes=cur.gcd(rem)
                    if yes.degree()>0: updated.append((yes,lost))
                    no=cur.exquo(yes)
                    if lost<misses and no.degree()>0: updated.append((no,lost+1))
                states=updated
                if not states: break
            if states:
                survivors.extend(g.monic() for g,k in states)
    unique=set(survivors)
    print(order,cosets,misses,'candidate branches',hits,'surviving distinct polynomials',len(unique),flush=True)
    if unique: print([f.as_expr() for f in list(unique)[:3]],flush=True)
    return unique


if __name__=='__main__':
    for args in [(5,[0,1],2),(3,[0,1,2],1),(3,[-1,0,1],1),(3,[-1,1,3],1)]:
        assert not check(*args)
