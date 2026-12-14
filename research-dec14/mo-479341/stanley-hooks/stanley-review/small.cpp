// Independent modular check for the gap between the analytic m<=2 argument
// and the order-12 certificate.  Build with clang++ -O3 -std=c++17 small.cpp -o small.
// The coefficient stream can be piped directly to python3 -B small.py.
#include <cstdint>
#include <cassert>
#include <iostream>
#include <numeric>
#include <algorithm>
#include <map>
#include <set>
#include <string>
#include <vector>
using namespace std;
using Z=int;
using V=vector<Z>;
Z p;
Z mul(Z a,Z b){return int64_t(a)*b%p;}
Z add(Z a,Z b){return (a+b)>=p?a+b-p:a+b;}
Z neg(Z a){return a?p-a:0;}
Z mpow(Z a,int e){Z b=1;for(;e;e/=2,a=mul(a,a))if(e&1)b=mul(a,b);return b;}
Z inv(Z a){assert(a>0);return mpow(a,p-2);}
bool prime(int a){for(int i=2;i*i<=a;i++)if(a%i==0)return false;return true;}
Z nonres;
Z root(Z a){
    if(!a)return 0;
    if(mpow(a,(p-1)/2)!=1)return -1;
    int m=__builtin_ctz(p-1),q=(p-1)>>m;
    Z c=mpow(nonres,q),t=mpow(a,q),r=mpow(a,(q+1)/2);
    while(t!=1){
        int i=0;
        for(Z s=t;s!=1;s=mul(s,s))++i;
        assert(0<i && i<m);
        Z b=mpow(c,1<<(m-i-1));
        r=mul(r,b);c=mul(b,b);t=mul(t,c);m=i;
    }
    assert(mul(r,r)==a);
    return r;
}
V parameters(int n){
    for(int a=2;a<p;++a){
        Z z=mpow(a,(p-1)/n);
        int ord=1;
        for(Z v=z;v!=1;v=mul(v,z))++ord;
        if(ord!=n)continue;
        V c;
        for(int i=1;i<=((n-1)/2);i++){
            Z s=add(mpow(z,i),mpow(z,n-i));
            c.push_back(mul(n,mul(add(2,s),inv(add(2,neg(s))))));
        }
        return c;
    }
    abort();
}
// Construct the incidence matrix from balanced parentheses, without pair overlays.
// All nonzero entries in a given row of the signed matrix have the same sign.
struct Primitive{
    vector<V> support;
    int dim=0;
    Primitive(int m):support(1<<(2*m)){
        for(int word=0;word<int(support.size());++word){
            if(__builtin_popcount(word)!=m)continue;
            V st,choices{0};
            bool valid=true;
            for(int j=0;j<2*m;j++){
                if((word>>j)&1)st.push_back(j);
                else{
                    if(st.empty()){valid=false;break;}
                    int i=st.back();st.pop_back();
                    V both;
                    for(int s:choices){both.push_back(s|(1<<i));both.push_back(s|(1<<j));}
                    choices.swap(both);
                }
            }
            if(valid){
                for(auto s:choices)support[s].push_back(dim);
                ++dim;
            }
        }
    }
    Z value(const V& y)const{
        assert(1UL<<y.size()==support.size());
        vector<V> a(dim,V(dim));
        for(int s=0;s<int(support.size());s++)if(support[s].size()){
            int u=1;
            for(int k=s;k;k&=k-1)u=mul(u,y[__builtin_ctz(k)]);
            for(auto i:support[s])for(auto j:support[s])a[i][j]=add(a[i][j],u);
        }
        Z val=1;
        for(int i=0;i<dim;++i){
            int z=i;
            while(z<dim && a[z][i]==0)++z;
            if(z==dim)return 0;
            if(z!=i){swap(a[i],a[z]);val=neg(val);}
            val=mul(val,a[i][i]);
            int r=inv(a[i][i]);
            for(int j=i+1;j<dim;++j){
                Z b=neg(mul(a[j][i],r));
                for(int k=i+1;k<dim;++k)a[j][k]=add(a[j][k],mul(b,a[i][k]));
            }
        }
        return val;
    }
};
// Lagrange interpolation through all points except the last, then a consistency check.
V interp(const V& x,const V& y){
    int l=int(y.size())-1;assert(l>0&&int(x.size())>l);
    V a{1},out(l);
    for(int i=0;i<l;i++){
        V t(a.size()+1);
        for(int j=0;j<int(a.size());j++){
            t[j+1]=a[j];t[j]=add(t[j],neg(mul(x[i],a[j])));
        }
        a.swap(t);
    }
    for(int i=0;i<l;i++){
        Z den=1;
        for(int j=0;j<l;j++)if(i!=j)den=mul(den,add(x[i],neg(x[j])));
        Z scale=mul(y[i],inv(den)),u=0;
        for(int j=l-1;j>=0;j--){
            u=add(a[j+1],mul(u,x[i]));
            out[j]=add(out[j],mul(scale,u));
        }
        assert(add(a[0],mul(x[i],u))==0);
    }
    int t=0;
    for(int j=l-1;j>=0;j--)t=add(out[j],mul(t,x[l]));
    assert(t==y[l]);return out;
}
struct Record{set<string> orbit;int m,b,d,bits;};
int main(){
    vector<Primitive> G;
    for(int m=0;m<=5;++m)G.emplace_back(m);
    int B[]={0,1,2,7,22,78};
    for(int n=7;n<=11;++n){
        int k=(n-1)/2;
        map<string,Record> records;
        int range=1;
        for(int i=0;i<k;i++)range*=3;
        for(int id=0;id<range;++id){
            int t=id,sum=0,b=1;string s;
            for(int i=0;i<k;++i){
                s+=char('0'+t%3);sum+=t%3;
                if(t%3==1)b*=2;
                t/=3;
            }
            if((n&1)&&(sum&1))continue;
            int m=(sum+1)/2;
            if(m<=2)continue;
            set<string> orbit;
            for(int h=1;h<n;++h)if(gcd(h,n)==1){
                string w(k,'?');
                for(int j=1;j<=k;++j){
                    int r=j*h%n;
                    w[min(r,n-r)-1]=s[j-1];
                }
                orbit.insert(w);
            }
            if(s==*orbit.begin())records[s]={orbit,m,b,b*B[m],int(orbit.size())*b*(m*G[m].dim+8*B[m])};
        }
        cerr<<"order "<<n<<": "<<records.size()<<" rational orbits"<<endl;
        p=1+((1<<30)-1)/n*n;
        for(int pass=0;;++pass){
            int d=0;
            for(auto& it:records)if(29*pass<=it.second.bits+1)d=max(d,it.second.d);
            if(!d)break;
            do{p-=n;}while(!prime(p));
            assert(p>(1<<29));
            for(nonres=2;mpow(nonres,(p-1)/2)==1;++nonres){}
            auto c=parameters(n);
            V grid;
            vector<vector<pair<Z,Z>>> roots;
            for(int u=0;int(grid.size())<d+2;u++){
                assert(u<p);
                vector<pair<Z,Z>> row;
                for(Z q:c){
                    Z a=add(2,mul(q,u)),v=root(add(mul(a,a),neg(4)));
                    if(v<0)break;
                    Z h=mul((p+1)/2,add(a,v));
                    assert(add(h,inv(h))==a);
                    row.push_back({h,inv(h)});
                }
                if(int(row.size())==k){grid.push_back(u);roots.push_back(row);}
            }
            for(const auto &[name,test]:records)if(29*pass<=test.bits+1){
                V F{1};
                for(auto s:test.orbit){
                    V values(test.d+2,1);
                    for(int i=0;i<int(values.size());++i)for(int mask=0;mask<test.b;++mask){
                        V y;int a=mask;
                        for(int j=0;j<k;j++){
                            auto [x,r]=roots[i][j];
                            if(s[j]=='2'){y.push_back(x);y.push_back(r);}
                            if(s[j]=='1'){y.push_back((a&1)?r:x);a/=2;}
                        }
                        if(y.size()&1)y.push_back(1);
                        assert(a==0&&int(y.size())==2*test.m);
                        values[i]=mul(values[i],G[test.m].value(y));
                    }
                    V f=interp(grid,values),h(F.size()+f.size()-1);
                    for(int i=0;i<int(F.size());i++)for(int j=0;j<int(f.size());j++)
                        h[i+j]=add(h[i+j],mul(F[i],f[j]));
                    F.swap(h);
                }
                cout<<n<<" "<<name<<" "<<p;
                for(auto x:F)cout<<" "<<x;
                cout<<"\n";
            }
        }
    }
}
