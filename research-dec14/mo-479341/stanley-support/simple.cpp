// Read with the finite check in main.tex. Build with assertions enabled.
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <string>
#include <climits>
static_assert(INT_MAX>=2147483647);
using namespace std;
#ifdef NDEBUG
#error Enable assertions
#endif

// h is a weakly decreasing list of column heights. Indices start at 1.
constexpr int L=16,N=158;
int h[L+1];
template<int p> struct Trace {
    static_assert(p>N+1 && p<256);
    int e[p][N+1]={},weight[N+1][p]={},inv[p]={};
    void init(){
        for(int i=1;i<p;i++){
            for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
            assert(inv[i]);
        }
        int f[N+2]={1},g[N+2]={1};
        for(int i=1;i<=N+1;i++){f[i]=f[i-1]*i%p; g[i]=g[i-1]*inv[i]%p;}
        for(int x=1;x<p;x++){
            e[x][0]=1;e[x][1]=x;
            for(int j=1;j<N;j++)
                e[x][j+1]=inv[j+1]*(((x-2*j)*e[x][j]-(j-1)*e[x][j-1])%p+p)%p;
            for(int n=1;n<=N;n++){
                int a=1,t=0;
                for(int k=0;k<=n;k++){t+=a*g[n+1-k];a=a*inv[x]%p;}
                weight[n][x]=(p-t%p)*f[n]%p;
            }
        }
    }
    int operator()(int r,int n)const{
        int answer=0;
        assert(1<=n && n<=N && 1<=r && r<=L && h[1]+r-1<=n);
        for(int x=1;x<p;x++){
            int M[L+1][L+1];
            for(int i=1;i<=r;i++)for(int j=1;j<=r;j++){
                int t=h[i]-i+j;
                M[i][j]=t<0?0:e[x][t];
            }
            int det=weight[n][x];
            for(int k=1;k<=r;k++){
                int i=k;
                while(i<=r&&!M[i][k])i++;
                if(i>r){det=0;break;}
                if(i!=k){
                    for(int j=k;j<=r;j++)swap(M[i][j],M[k][j]);
                    det=p-det;
                }
                det=det*M[k][k]%p;
                for(int u=k+1;u<=r;u++)if(M[u][k]){
                    int b=(p-M[u][k])*inv[M[k][k]]%p;
                    for(int j=k+1;j<=r;j++)M[u][j]=(M[u][j]+b*M[k][j])%p;
                }
            }
            answer+=det;
        }
        return answer%p;
    }
};
Trace<163> F;Trace<167> G;Trace<173> H;
int hits[4]={},total=0,largest=0;
void show(int r){for(int i=1;i<=r;i++)printf(" %d",h[i]);puts("");}
void inspect(int r,int n){
    for(int i=5;i<=r;i++)if(h[i]-(i==r?0:h[i+1])>=5)return;
    for(int t=5;t<=9;t++)if(count(h+1,h+r+1,t)>=5)return;
    bool reach[N+1]={true};
    for(int i=1;i<=r;i++)for(int s=n;s>=h[i];s--)reach[s]|=reach[s-h[i]];
    if(reach[n/2])return;
    ++total; largest=max(largest,n);
    if(F(r,n))++hits[0];
    else if(G(r,n))++hits[1];
    else if(H(r,n))++hits[2];
    else {++hits[3];printf("residual");show(r);}
}
void tails(int r,int v){
    if(r>=2)for(int l=0;l<=h[2]-2;l++){
        for(int j=1;j<=l;j++)h[r+j]=1;
        for(h[1]=h[2];h[1]<=v+l;h[1]++)inspect(r+l,v+l+h[1]);
    }
    if(r<9)for(int x=2;x<=(r==1?9:h[r]);x++){
        h[r+1]=x;tails(r+1,v+x);
    }
}
void sample(int n,int m,int r,int size){
    if(!n){printf("sample %d %d %d",F(r,size),G(r,size),H(r,size));show(r);return;}
    for(int t=1;t<=min(m,n);t++) {h[r+1]=t;sample(n-t,t,r+1,size);}
}
int main(int argc,char**argv){
    F.init();G.init();H.init();
    if(argc==2 && string(argv[1])=="test"){
        for(int n=1;n<=12;n++)sample(n,n,0,n);
        return 0;
    }
    assert(argc==1);
    tails(1,0);
    printf("checked %d, largest order %d\n",total,largest);
    printf("nonzero 163 %d, then 167 %d, then 173 %d, residual %d\n",
        hits[0],hits[1],hits[2],hits[3]);
}

