// Enumerate angular seven-sets with at most eight unoriented differences in C_M.
// The output uses affine equivalence in C_M, including all multipliers coprime to M.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using Shape = std::array<int, 7>;
using Row = std::array<int, 6>;

struct Enumerator {
    int m, anchor, current[7]{}, dist[129][129]{};
    std::vector<int> units;
    std::set<Shape> seen;
    int all = 0, rigid = 0;
    explicit Enumerator(int order) : m(order) {
        for (int i=1;i<m;++i) if(std::gcd(i,m)==1) units.push_back(i);
        for (int i=0;i<m;++i) for(int j=0;j<m;++j) {
            const int d=std::abs(i-j);
            dist[i][j]=std::min(d,m-d);
        }
    }

    Shape canonical() {
        Shape best; best.fill(m);
        for(int origin:current) for(int u:units) {
            Shape b{};
            for(int j=0;j<7;++j) b[j]=((m+current[j]-origin)*u)%m;
            std::sort(b.begin(),b.end());
            best=std::min(best,b);
        }
        return best;
    }

    // All minors have absolute value <= 2^6, so exact rational rank equals rank mod 257.
    int relation_rank(const Shape& b) {
        std::array<Row,6> pivots{};
        std::array<Row,129> first{};
        bool used[129]{};
        int rank=0;
        const auto impose=[&](Row v) {
            for(int p=0;p<6;++p) {
                v[p]=(v[p]%257+257)%257;
                if(!v[p]) continue;
                if(pivots[p][p]) {
                    int c=v[p];
                    for(int j=p;j<6;++j) v[j]=(v[j]-c*pivots[p][j])%257;
                } else {
                    int inv=1;
                    while(inv*v[p]%257!=1) ++inv;
                    for(int j=p;j<6;++j) pivots[p][j]=(v[j]*inv%257+257)%257;
                    ++rank;
                    break;
                }
            }
        };
        for(int i=0;i<7;++i) for(int j=0;j<7;++j) if(i!=j) {
            const int r=(b[j]-b[i]+m)%m;
            Row v{};
            if(i) --v[i-1];
            if(j) ++v[j-1];
            if(used[r]) {
                for(int k=0;k<6;++k) v[k]-=first[r][k];
                impose(v);
            } else {
                used[r]=true; first[r]=v;
            }
        }
        return rank;
    }

    void extend(int count,int start,unsigned long long palette,int labels) {
        if(count==7) {
            int g=m; for(int a:current) g=std::gcd(g,a);
            if(g!=1) return;
            const Shape b=canonical();
            if(!seen.insert(b).second) return;
            ++all;
            int rank=relation_rank(b);
            if(rank==6) ++rigid;
            std::cout<<m<<" "<<rank;
            for(int a:b) std::cout<<" "<<a;
            std::cout<<"\n";
            return;
        }
        for(int v=start; v<m-(6-count); ++v) {
            if(v==anchor) continue;
            unsigned long long next=palette;
            int size=labels;
            for(int i=0;i<count;++i) {
                const int d=dist[v][current[i]];
                const auto bit=1ULL<<(d-1);
                if(!(next&bit)) {next|=bit; if(++size>8) break;}
            }
            if(size>8) continue;
            current[count]=v;
            extend(count+1,v+1,next,size);
        }
    }
    void run() {
        // A unit can send any chosen nonzero difference to its gcd with m.
        // It is enough to use the smallest gcd among differences in each configuration.
        for(anchor=1;anchor*2<=m;++anchor) if(m%anchor==0) {
            current[0]=0; current[1]=anchor;
            extend(2,1,1ULL<<(anchor-1),1);
        }
        if(rigid) std::cerr<<m<<": "<<rigid<<" isolated affine orbits of "<<all<<"\n";
    }
};

int main(int argc,char** argv) {
    int lo=argc>1?std::atoi(argv[1]):7, hi=argc>2?std::atoi(argv[2]):64;
    if(lo<7 || hi>64 || lo>hi) return 2;
    for(int m=lo;m<=hi;++m) Enumerator(m).run();
}
