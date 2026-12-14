#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using Z=uint32_t;
using Wide=uint64_t;
static Z p;
static Wide recip;
inline Z reduce(Wide x){
    Wide q=(Wide)((__uint128_t)x*recip>>64);
    Wide r=x-q*p;
    return (Z)(r>=p?r-p:r);
}
inline Z mult(Z x,Z y){return reduce((Wide)x*y);}
inline Z addm(Z x,Z y){Z z=x+y;return z>=p?z-p:z;}
inline Z subm(Z x,Z y){return x>=y?x-y:x+p-y;}
Z powm(Z x,Z y){Z a=1;while(y){if(y&1)a=mult(a,x);x=mult(x,x);y>>=1;}return a;}
Z invm(Z x){assert(x);return powm(x,p-2);}
bool prime(Z x){
    for(Z d=2;d*d<=x;++d)if(x%d==0)return false;
    return true;
}
using Link=vector<int>;
vector<Link> matchings(int m){
    if(!m)return {{}};
    vector<Link> result;
    for(int k=0;k<m;++k){
        for(const auto &a:matchings(k))for(const auto &b:matchings(m-1-k)){
            Link l={2*k+1};
            for(auto x:a)l.push_back(x+1);
            l.push_back(0);
            for(auto x:b)l.push_back(x+2*k+2);
            result.push_back(l);
        }
    }
    return result;
}
struct Gram {
    int m,r;
    vector<vector<pair<int,int>>> masks;
    vector<Z> L,prod,prodInv;
    Gram(int n):m(n){
        auto links=matchings(m);r=int(links.size());
        for(int i=0;i<r;++i)for(int j=0;j<=i;++j){
            vector<pair<int,int>> u;
            int visited=0;
            for(int k=0;k<2*m;++k)if((visited&(1<<k))==0){
                int a=0,b=0,t=k;
                do{
                    a |= (1<<t);
                    t=links[i][t];
                    b |= (1<<t);
                    t=links[j][t];
                }while(t!=k);
                visited |= a|b;
                u.push_back({a,b});
            }
            masks.push_back(u);
        }
        L.resize(r*r);prod.resize(1<<(2*m));prodInv.resize(prod.size());
    }
    Z det(const Z* y){
        int count=1<<(2*m);
        prod[0]=1;
        for(int k=1;k<count;++k) prod[k]=mult(prod[k&(k-1)],y[__builtin_ctz(k)]);
        int h=0;
        for(int i=0;i<r;++i)for(int j=0;j<=i;++j){
            Z a=1;
            for(auto e:masks[h++])a=mult(a,addm(prod[e.first],prod[e.second]));
            L[i*r+j]=L[j*r+i]=a;
        }
        Z d=1;
        for(int k=0;k<r;++k){
            int pos=k;
            while(pos<r && !L[pos*r+k])++pos;
            if(pos==r)return 0;
            if(pos!=k){for(int j=k;j<r;++j)swap(L[k*r+j],L[pos*r+j]);d=d?p-d:0;}
            Z pivot=L[k*r+k];d=mult(d,pivot);
            if(k==r-1)break;
            Z q=invm(pivot);
            for(int i=k+1;i<r;++i){
                Z a=mult(q,L[i*r+k]);
                if(!a)continue;
                for(int j=k+1;j<r;++j)L[i*r+j]=subm(L[i*r+j],mult(a,L[k*r+j]));
            }
        }
        return d;
    }
};
struct Case {
    string digits; int h,m,c,s,branches,degree,bits,count;
};
using Roots=array<array<Z,2>,5>;
Z evaluate(const Case &a,Gram &g,const Roots &r){
    Z ans=1;
    for(int field=0;field<a.c;++field)for(int l=0;l<a.branches;++l){
        Z y[12],normal=1;
        int n=0,s=0;
        for(int j=0;j<5;++j){
            int k=field&&(j==0||j==4)?4-j:j;
            if(a.digits[j]=='2'){y[n++]=r[k][0];y[n++]=r[k][1];}
            if(a.digits[j]=='1'){
                int b=(l>>s)&1;
                y[n++]=r[k][b];
                normal=mult(normal,r[k][1-b]);
                ++s;
            }
        }
        if(a.h)y[n++]=1;
        assert(n==2*a.m);
        Z d=g.det(y);
        if(g.r%2==0)d=mult(d,powm(normal,g.r/2));
        ans=mult(ans,d);
    }
    return ans;
}
vector<Z> interpolate(const vector<Z>& x,vector<Z> y,const vector<Z>& inv){
    int n=int(y.size());
    for(int l=1;l<n;++l)for(int i=n-1;i>=l;--i)y[i]=mult(subm(y[i],y[i-1]),inv[x[i]-x[i-l]]);
    for(int i=n-2;i>=0;--i)for(int j=i;j<n-1;++j)y[j]=subm(y[j],mult(x[i],y[j+1]));
    return y;
}
int main(int argc,char**argv){
    int lo=1,hi=5;
    if(argc>1)lo=stoi(argv[1]);
    if(argc>2)hi=stoi(argv[2]);
    vector<Gram> grams;for(int m=0;m<=5;++m)grams.emplace_back(m);
    vector<Case> tests;
    int maxCount=0;
    for(int num=0;num<243;++num){
        string digits;
        int x=num,k=0,s=0;
        for(int j=0;j<5;++j){int l=x%3;x/=3;digits.push_back(char('0'+l));k+=l;s+=int(l==1);}
        int h=k%2,m=(h+k)/2;
        if(m<lo||m>hi||digits[0]>digits[4])continue;
        int c=1+(digits[0]!=digits[4]),r=grams[m].r;
        int b=1<<max(0,s-int(r%2==0));
        int d=c*b*r*k/2;
        int bits=c*b*r*m+6*d;
        int count=(bits+2+28)/29;
        tests.push_back({digits,h,m,c,s,b,d,bits,count});
        maxCount=max(maxCount,count);
    }
    Z candidate=1073741823;
    candidate-= (candidate+1)%12;
    cerr<<tests.size()<<" cases, "<<maxCount<<" primes"<<endl;
    for(int iter=0;iter<maxCount;++iter){
        while(!prime(candidate))candidate-=12;
        p=candidate;candidate-=12;
        assert((p%12)==11 && p>(1u<<29));
        recip=~Wide(0)/p;
        Z a=powm(3,(p+1)/4);
        assert(mult(a,a)==3);
        Z c[5]={addm(21,mult(12,a)),9,3,1,subm(21,mult(12,a))};
        vector<Z> grid;
        vector<Roots> roots;
        int size=0;
        for(const auto &test:tests)if(test.count>iter)size=max(size,test.degree+2);
        for(Z t=0;int(grid.size())<size;++t){
            Roots row;
            bool works=true;
            for(int j=0;j<5;++j){
                Z w=addm(2,mult(c[j],t));
                Z h=mult(w,(p+1)/2);
                Z disc=subm(mult(h,h),1);
                Z v=powm(disc,(p+1)/4);
                if(mult(v,v)!=disc){works=false;break;}
                row[j]={addm(h,v),subm(h,v)};
                assert(mult(row[j][0],row[j][1])==1);
            }
            if(works){grid.push_back(t);roots.push_back(row);}
        }
        vector<Z> inv(grid.back()+1,1);
        for(Z j=2;j<inv.size();++j)inv[j]=p-mult(p/j,inv[p%j]);
        for(const auto &test:tests)if(test.count>iter){
            auto &g=grams[test.m];
            vector<Z> y(test.degree+1);
            for(int i=0;i<=test.degree;++i)y[i]=evaluate(test,g,roots[i]);
            auto coeff=interpolate(grid,y,inv);
            Z q=0;
            for(auto i=coeff.rbegin();i!=coeff.rend();++i)q=addm(*i,mult(q,grid[test.degree+1]));
            assert(q==evaluate(test,g,roots[test.degree+1]));
            cout<<test.digits<<" "<<test.m<<" "<<test.bits<<" "<<p;
            for(Z val:coeff)cout<<" "<<val;
            cout<<"\n";
        }
        if(iter%20==0)cerr<<"prime "<<iter<<" of "<<maxCount<<endl;
    }
}
