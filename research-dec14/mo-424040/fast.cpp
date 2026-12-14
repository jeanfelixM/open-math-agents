// Same midpoint recursion as count.py, sorted by queue word.
// Compile with clang++ -O3 -std=c++17 fast.cpp -o ./pap424040
// 0 <= n <= 55. All count operations are checked for overflow.
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <stdexcept>
#include <iostream>

using W = uint64_t;
using Wide = __uint128_t;
template<class T> T add(T a, T b) {
    T r;
    if (__builtin_add_overflow(a,b,&r)) throw std::overflow_error("count");
    return r;
}
struct Cell { W w,a,b; };
using Table = std::vector<Cell>;
int height(W x) { return 63-__builtin_clzll(x); }
W high(W x) { return W(1)<<height(x); }
W flip(W x) { return x^(high(x)-1); }
W push(W x) { return x+high(x); }
W mirror(W x,int delta) {
    W v=1;
    while(x!=1) {
        v=(v<<1)|((x^delta)&1);
        x>>=1;
    }
    return v;
}
std::string decimal(Wide x) {
    std::string s;
    do { s+=char('0'+x%10); x/=10; } while(x);
    std::reverse(s.begin(),s.end());
    return s;
}
Cell findword(const Table &T,W x) {
    auto p=std::lower_bound(T.begin(),T.end(),x,[](Cell t,W a){return t.w<a;});
    if (p==T.end() || p->w!=x) return Cell{x,0,0};
    return *p;
}
// T has cost n, P has cost n-1. Construct the table at n+1
// by merging the monotonically ordered push, pop and separator lists.
Table next_table(const Table &T,Table &P,int delta) {
    Table U;
    U.reserve(T.size()*17/10+40);
    // Complement reverses the order within each height.
    size_t i=0,j=0,k=0;
    for(size_t p=0;p<P.size();){
        auto q=p+1;
        W lead=high(P[p].w);
        while(q<P.size() && P[q].w<2*lead) ++q;
        std::reverse(P.begin()+p,P.begin()+q);
        p=q;
    }
    while(true){
        while(j<T.size() && (!T[j].a || T[j].w==1 || (T[j].w&1)!=W(delta)))++j;
        while(k<P.size() && height(P[k].w)%2!=delta)++k;
        W A=i<T.size()?push(T[i].w):UINT64_MAX;
        W B=j<T.size()?(T[j].w>>1):UINT64_MAX;
        W C=k<P.size()?flip(P[k].w):UINT64_MAX;
        W w=std::min({A,B,C});
        if(w==UINT64_MAX)break;
        Cell z{w,0,0};
        if(w==A){z.b=add(T[i].a,T[i].b);++i;}
        if(w==B){z.a=T[j++].a;}
        if(w==C){z.a=add(z.a,add(P[k].a,P[k].b));++k;}
        if(!U.empty()&&U.back().w>=z.w)throw std::logic_error("order");
        U.push_back(z);
    }
    return U;
}
void run(int N,int delta) {
    Table T{{1,1,0}},P;
    Wide central=0;
    for(int n=0;n<=N;++n){
        Wide split=0,tick=0;
        for(auto t:T) {
            W r=mirror(t.w,delta);
            if(r>=t.w) {
                auto p=findword(T,r);
                Wide s=add(Wide(t.a)*add(p.a,p.b),Wide(t.b)*p.a);
                split=add(split,r==t.w?s:add(s,s));
            }
            if(height(t.w)%2==delta && flip(r)>=t.w) {
                auto p=findword(T,flip(r));
                Wide v=Wide(add(t.a,t.b))*add(p.a,p.b);
                tick=add(tick,flip(r)==t.w?v:add(v,v));
            }
        }
        std::cout<<n<<'\t'<<delta<<'\t'<<decimal(add(split,central))<<'\t'<<T.size()<<std::endl;
        if(n==N)break;
        central=tick;
        auto U=next_table(T,P,delta);
        P=std::move(T); T=std::move(U);
    }
}
int main(int argc,char **argv){
    int n=(argc>1)?std::stoi(argv[1]):40;
    if(n<0||n>55)return 1;
    std::cout<<"n\tdelta\tcount\tqueues"<<std::endl;
    run(n,0); run(n,1);
}
