// Enumerate balanced words directly, quotient their partner arrays by physical
// dihedral symmetry, and count overlay components by alternating colored arcs.
// Output dimension followed by rows of orbit size, connected counts, and marks.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using Word = std::vector<uint8_t>;

void emit(int n, int opens, int closes, Word& word, std::vector<int>& stack,
          std::vector<Word>& words) {
    if (closes == n) { words.push_back(word); return; }
    const int pos = opens + closes;
    if (opens < n) {
        stack.push_back(pos);
        emit(n,opens+1,closes,word,stack,words);
        stack.pop_back();
    }
    if (!stack.empty()) {
        int left = stack.back(); stack.pop_back();
        word[left]=pos; word[pos]=left;
        emit(n,opens,closes+1,word,stack,words);
        stack.push_back(left);
    }
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    int n = std::atoi(argv[1]);
    if (n<5 || n>15) return 2;
    int sites = 2*n;
    std::vector<Word> words;
    std::vector<int> stack;
    Word temp(sites); emit(n,0,0,temp,stack,words);
    std::map<Word,int> index;
    std::vector<int> reps,owner(words.size(),-1),sizes;
    for(int u=0;u<int(words.size());++u) index.emplace(words[u],u);
    if (index.size()!=words.size()) return 3;
    for(int u=0;u<int(words.size());++u) if(owner[u]<0) {
        int d=reps.size(); reps.push_back(u); sizes.push_back(0);
        for(int s: {-1,1}) for(int offset=0;offset<sites;++offset) {
            for(int i=0;i<sites;++i) temp[(sites+s*i+offset)%sites]=(sites+s*words[u][i]+offset)%sites;
            int v=index.at(temp);
            if(owner[v]==-1) { owner[v]=d; ++sizes[d]; }
            else if(owner[v]!=d) return 4;
        }
    }
    const int d=reps.size();
    std::ofstream out(argv[2]); out<<words.size()<<' '<<d<<'\n';
    for(int i=0;i<d;++i) {
        const Word& top=words[reps[i]];
        std::vector<int> a(d),b(d);
        for(int u=0;u<int(words.size());++u) {
            const Word& bot=words[u]; uint32_t unused=(1u<<sites)-1;
            int longest=0;
            while(unused) {
                int seed=__builtin_ctz(unused),k=seed,length=0;
                do {
                    unused &= ~(1u<<k); k=top[k];
                    unused &= ~(1u<<k); k=bot[k]; ++length;
                } while(k!=seed);
                longest=std::max(longest,length);
            }
            const int j=owner[u], f=n-longest;
            if(!f) ++a[j];
            else if(2*longest>n) b[j]+=f*f+f+1;
        }
        out<<sizes[i];for(int c:a) out<<' '<<c; for(int c:b)out<<' '<<c; out<<'\n';
    }
}
