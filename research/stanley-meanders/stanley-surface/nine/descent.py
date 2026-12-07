"""Distinguish the twelve geometric factors (one per inverse pair) at order nine."""
from flint import nmod_mat
from sector_nine import P, Sectors


def main():
    s=Sectors()
    sectors=[(0,1),(0,-1),(9,1),(9,-1)]+[(k,None) for k in range(1,9)]
    vals={};dims={}
    for key in sectors:
        _,b,c=s.matrices(*key); d=len(b); dims[key]=d
        val=int(nmod_mat(((b+3*c)%P).tolist(),P).charpoly()(1))
        vals[key]=val
        print(key,d,val)
    assert len(set(vals.values()))==12
    fixed=sum(dims[key] for key in sectors[:4]); paired=sum(dims[key] for key in sectors[4:]); assert fixed+2*paired==4862
    degrees=[9*dims[key] for key in sectors[:4]]+[9*sum(dims[k,None] for k in orbit) for orbit in [(3,),(6,),(2,4,8),(1,5,7)]]
    assert degrees==[1575,945,945,1449,2385,2511,7452,7074]
    print('rational degrees',degrees,'multiplicities',4*[1]+4*[2]); assert sum(degrees[:4])+2*sum(degrees[4:])==9*4862


if __name__=='__main__':main()
