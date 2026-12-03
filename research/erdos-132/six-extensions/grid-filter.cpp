// Necessary division-free trilateration conditions over two phase lists.
// Each input coordinate differs from the true coordinate by at most one
// unit at scale 2^44. Every multiplication rounds down by less than a unit.
#include <array>
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>
#ifdef _MSC_VER
#include <intrin.h>
#endif

using Int=long long;
static_assert(sizeof(Int)==8);
const Int scale=1LL<<44;
Int fxmul(Int a,Int b){
#ifdef _MSC_VER
    Int hi; unsigned long long lo=_mul128(a,b,&hi);
    return static_cast<Int>(__shiftright128(lo,static_cast<unsigned long long>(hi),44));
#else
    return static_cast<Int>((static_cast<__int128>(a)*b)>>44);
#endif
}
struct Point { Int x, y; };
struct Box { Int lx,hx,ly,hy; };
struct Exponent { int a, b; };
struct Seed { int i, j, k; };
using Triangle = std::array<int,3>;
const std::array<Exponent,6> site{{{0,0},{0,1},{1,0},{1,1},{2,0},{2,1}}};
const std::array<Exponent,7> chord{{{1,0},{2,0},{0,1},{1,1},{-1,1},{2,1},{-2,1}}};
const std::array<Triangle,7> triangles{{{0,1,2},{1,3,5},{2,3,4},{0,4,5},
                                       {0,1,3},{0,2,3},{2,4,5}}};
Point mult(Point a, Point b){return {fxmul(a.x,b.x)-fxmul(a.y,b.y),
                                    fxmul(a.x,b.y)+fxmul(a.y,b.x)};}
Point conjugate(Point a){return {a.x,-a.y};}
Int floor_div(Int a,Int d){
#ifdef _MSC_VER
    Int hi,rem;auto lo=_mul128(a,scale,&hi);
    auto q=_div128(hi,static_cast<unsigned long long>(lo),d,&rem);
    return q-(rem<0);
#else
    auto v=static_cast<__int128>(a)*scale;
    return static_cast<Int>(v/d-(v%d<0));
#endif
}
std::pair<Int,Int> coordinate(Int x,Int d){
    if(d<0){d=-d;x=-x;}
    if(d<=4000)return {-3*scale,3*scale};
    Int lo=x-1540,hi=x+1540;
    return {std::max(-3*scale,floor_div(lo,lo<0?d-1540:d+1540)),
            std::min(3*scale,-floor_div(-hi,hi<0?d+1540:d-1540))};
}
bool same(Exponent a,Exponent b){
    return (a.a==b.a && a.b==b.b)||(a.a==-b.a && a.b==-b.b);
}
bool circular(Exponent x, Exponent anchor,int l){
    return same({x.a-anchor.a,x.b-anchor.b},chord[l]);
}
std::vector<Seed> seeds(Triangle t){
    std::vector<Seed> r;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)for(int k=0;k<7;k++){
        if(i==j && i==k) continue;
        bool on_circle=false;
        for(int s:{-1,1}){
            Exponent q{site[t[0]].a+s*chord[i].a,site[t[0]].b+s*chord[i].b};
            if(circular(q,site[t[1]],j)&&circular(q,site[t[2]],k))on_circle=true;
        }
        if(!on_circle)r.push_back({i,j,k});
    }
    return r;
}
bool survives(Point z,Point w,const std::array<std::vector<Seed>,7>& tests,
              std::vector<int>* accepted=nullptr){
    Point zz=mult(z,z),zw=mult(z,w),zzw=mult(zz,w);
    std::array<Point,6> u{{{scale,0},w,z,zw,zz,zzw}};
    std::array<Int,7> o{{2*scale-2*z.x,2*scale-2*zz.x,2*scale-2*w.x,2*scale-2*zw.x,
                         2*scale-2*mult(conjugate(z),w).x,2*scale-2*zzw.x,
                         2*scale-2*mult(conjugate(zz),w).x}};
    Int gap=4*scale;
    for(int i=0;i<7;i++){
        gap=std::min(gap,o[i]-48);
        for(int j=0;j<i;j++)gap=std::min(gap,std::abs(o[i]-o[j])-96);
    }
    const Int separation=gap/4;
    std::vector<Box> groups;
    groups.reserve(10);
    for(int t=0;t<7;t++) {
        Triangle ids=triangles[t];Point i=u[ids[0]],j=u[ids[1]],k=u[ids[2]];
        const Int a=2*(i.x-j.x),b=2*(i.y-j.y),c=2*(i.x-k.x),d=2*(i.y-k.y);
        const Int determinant=fxmul(a,d)-fxmul(b,c), dx=fxmul(determinant,i.x),
                  dy=fxmul(determinant,i.y),dd=fxmul(determinant,determinant);
        for(Seed s:tests[t]) {
            Int l=o[s.i],m=o[s.j]-l,n=o[s.k]-l;
            Int X=fxmul(m,d)-fxmul(n,b),Y=fxmul(a,n)-fxmul(c,m);
            Int x=X-dx,y=Y-dy;
            Int residual=fxmul(x,x)+fxmul(y,y)-fxmul(l,dd);
            if(std::abs(residual)>4000000)continue;
            Int extra=0;
            bool found=false,possible=true;
            for(Point p:u){
                Int v=fxmul(X,2*(i.x-p.x))+fxmul(Y,2*(i.y-p.y));
                bool old=false;
                for(Int label:o)if(std::abs(v+fxmul(l-label,determinant))<=100000){
                    old=true;break;
                }
                if(old)continue;
                if(found && std::abs(v-extra)>100000){possible=false;break;}
                found=true;extra=v;
            }
            if(!possible)continue;
            if(std::abs(X)>3*std::abs(determinant)+7000 ||
               std::abs(Y)>3*std::abs(determinant)+7000)continue;
            if(accepted){
                accepted->push_back(343*t+49*s.i+7*s.j+s.k);
                continue;
            }
            auto bx=coordinate(X,determinant),by=coordinate(Y,determinant);
            if(bx.first>bx.second || by.first>by.second)continue;
            Box here{bx.first,bx.second,by.first,by.second};
            bool merged=false;
            for(Box& g:groups){
                Box u{std::min(g.lx,here.lx),std::max(g.hx,here.hx),
                      std::min(g.ly,here.ly),std::max(g.hy,here.hy)};
                if(2*std::max(u.hx-u.lx,u.hy-u.ly)<separation){g=u;merged=true;break;}
            }
            if(!merged)groups.push_back(here);
            if(groups.size()>=10)return true;
        }
    }
    return false;
}
int main(int argc,char**argv){
    if(argc!=2 && argc!=3 && argc!=4)return 2;
    std::ifstream in(argv[1]);int na,nb;
    if(!(in>>na>>nb)||na<=0||nb<=0)return 3;
    std::vector<Point>a(na),b(nb);
    for(Point& p:a)if(!(in>>p.x>>p.y))return 4;
    for(Point& p:b)if(!(in>>p.x>>p.y))return 5;
    std::array<std::vector<Seed>,7> tests;
    for(int t=0;t<7;t++)tests[t]=seeds(triangles[t]);
    for(int mask=0;mask<64;mask++){
        int hits=0;for(int bit=0;bit<6;bit++)hits+=(mask>>bit)&1;
        if(hits!=4)continue;
        bool covered=false;
        for(Triangle t:triangles){
            int three=(1<<t[0])|(1<<t[1])|(1<<t[2]);
            if((three&mask)==three)covered=true;
        }
        if(!covered)return 7;
    }
    if(argc==3){
        std::ifstream pairs(argv[2]);int i,j;
        if(!pairs)return 8;
        while(pairs>>i>>j){
            if(i<0||j<0||i>=na||j>=nb)return 9;
            std::vector<int> accepted;
            survives(a[i],b[j],tests,&accepted);
            std::cout<<i<<" "<<j;
            for(int seed:accepted)std::cout<<" "<<seed;
            std::cout<<"\n";
        }
        return pairs.eof()?0:10;
    }
    int lo=argc==4?std::atoi(argv[2]):0,hi=argc==4?std::atoi(argv[3]):na;
    if(lo<0||lo>hi||hi>na)return 6;
    for(int i=lo;i<hi;i++)for(int j=0;j<nb;j++)
        if(survives(a[i],b[j],tests))std::cout<<i<<" "<<j<<"\n";
}
