// Verify the inverse catalogue using smallest adjacent angular gap as anchor.
// Build with a C++17 compiler and pass the saved seven-models-7-64.txt path.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>

using Shape = std::array<int, 7>;
using Row = std::array<int, 6>;
using Mask = std::uint64_t;
struct Model { Shape sites; int rank; };

Mask key(const Shape &a) {
    Mask x = 0;
    for (int v : a) x = 128*x+v;
    return x;
}

int independent_rank(const Shape &a, int m) {
    // Include every pair equation and use a different prime. Every relevant
    // minor has magnitude <= 128 by the incidence determinant expansion.
    constexpr int p = 1009;
    std::vector<Row> rows;
    std::array<std::vector<Row>,128> classes;
    for(int i=0;i<7;i++) for(int j=0;j<7;j++) if(i!=j) {
        Row incidence{};
        if(i) incidence[i-1]--;
        if(j) incidence[j-1]++;
        auto &prior=classes[(a[j]-a[i]+m)%m];
        for(const auto &q:prior) {
            Row eq{};
            for(int c=0;c<6;c++) eq[c]=incidence[c]-q[c];
            rows.push_back(eq);
        }
        prior.push_back(incidence);
    }
    int rank=0;
    for(int c=0;c<6;c++) {
        std::size_t pivot=rank;
        while(pivot<rows.size() && rows[pivot][c]==0) pivot++;
        if(pivot==rows.size()) continue;
        std::swap(rows[rank],rows[pivot]);
        for(std::size_t i=rank+1;i<rows.size();i++) {
            int coeff=rows[i][c];
            if(!coeff) continue;
            for(int j=c+1;j<6;j++)
                rows[i][j]=(rows[rank][c]*rows[i][j]-coeff*rows[rank][j])%p;
            rows[i][c]=0;
        }
        rank++;
    }
    return rank;
}

struct Test {
    int m, gap, matched=0;
    Shape path{};
    std::vector<bool> reached;
    std::unordered_map<Mask,int> table;
    std::array<std::array<Mask,128>,128> chord{};
    explicit Test(int order, const std::vector<Model> &models):
        m(order), reached(models.size()) {
        for(int i=0;i<m;i++) for(int j=i+1;j<m;j++) {
            int d=std::min(j-i,m-(j-i));
            chord[i][j]=Mask(1)<<(d-1);
        }
        for(std::size_t t=0;t<models.size();t++){
            auto a=models[t].sites;
            if(independent_rank(a,m)!=models[t].rank) throw 1;
            for(int u=1;u<m;u++) if(std::gcd(u,m)==1) for(int x:a) {
                Shape transformed{};
                for(int i=0;i<7;i++) transformed[i]=((a[i]-x+m)*u)%m;
                std::sort(transformed.begin(),transformed.end());
                auto result=table.emplace(key(transformed),int(t));
                if(result.first->second!=int(t)) throw 2;
            }
        }
    }
    void grow(int size,Mask distances) {
        if(size==7) {
            int g=m; for(int a:path) g=std::gcd(g,a);
            if(g!=1) return;
            auto it=table.find(key(path));
            if(it==table.end()) {
                std::cerr<<"Unlisted m="<<m<<" set:";
                for(int x:path) std::cerr<<" "<<x;
                std::cerr<<"\n"; throw 3;
            }
            if(!reached[it->second]) { reached[it->second]=true;matched++; }
            return;
        }
        for(int x=path[size-1]+gap;x<=m-(7-size)*gap;x++) {
            Mask next=distances;
            for(int i=0;i<size;i++) next|=chord[path[i]][x];
            // Eight applications of v &= v-1 clear the eight lowest bits.
            Mask rest=next;
            for(int i=0;i<8 && rest;i++) rest&=rest-1;
            if(rest) continue;
            path[size]=x;
            grow(size+1,next);
        }
    }
    int run() {
        for(gap=1;gap<=m/7;gap++) {
            path[1]=gap;
            grow(2,chord[0][gap]);
        }
        if(std::count(reached.begin(),reached.end(),false)) throw 4;
        return matched;
    }
};

int main(int argc,char **argv) {
    std::array<std::vector<Model>,129> catalog;
    for(int i=1;i<argc;i++) {
        std::ifstream input(argv[i]);
        if(!input) return 2;
        int m,rank;
        while(input>>m>>rank) {
            Model model{}; model.rank=rank;
            for(int &x:model.sites) input>>x;
            catalog[m].push_back(model);
        }
    }
    int total=0;
    for(int m=7;m<=64;m++) {
        total+=Test(m,catalog[m]).run();
        if(m%16==0) std::cout<<"checked through "<<m<<", "<<total<<" classes\n"<<std::flush;
    }
}
