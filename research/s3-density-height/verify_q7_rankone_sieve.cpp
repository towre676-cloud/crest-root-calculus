// Exact, self-contained rational-height sieve for the 46 q=7 Sel2=3 twists.
// Source of the bound: independent exact Sylvester-Bezout rank<=1 theorem.
// Check all reduced (a,b) with 0<a<=b<=B, 2*a!=b. All orbit points
// of S3 have such a representative. For the pair (a,b), z=6a/b and
// N=prod( (6a)^2 - (r_i b)^2 ), r=(42,10,3).
// A rational C_A point forces N=A*square. The modular sieve only removes
// candidates where A*N is a NONSQUARE at some good prime. It never
// removes a rational point; exact 128-bit integer sqrt tests all survivors.
// G++ -O3 -std=c++17 verify_q7_rankone_sieve.cpp -o verify_q7_rankone_sieve
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <map>
#include <sstream>

using U64=uint64_t;using U128=__uint128_t;using I128=__int128_t;
static constexpr int PCOUNT=24;

int modpow(int a,int e,int p){long long r=1,b=a%p;while(e){if(e&1)r=r*b%p;b=b*b%p;e>>=1;}return int(r);}
int ls(int v,int p){v%=p;if(v<0)v+=p;if(v==0)return 0;return modpow(v,(p-1)/2,p)==1 ? 1:-1;}
bool prime(int n){if(n<2)return false;for(int p=2;p*p<=n;p++)if(n%p==0)return false;return true;}
U64 root128(U128 x){
    // integer square root; sqrt(x) is below 2^64 for this bounded q7 sweep.
    long double approx=sqrtl((long double)x);
    U64 r=(U64)approx;
    while((U128)r*r>x)--r;
    while((U128)(r+1)*(r+1)<=x)++r;
    return r;
}
I128 sexticN(int a,int b){
    I128 n=1;
    for(int r:std::array<int,3>{42,10,3}){
        I128 x=I128(6)*a,y=I128(r)*b;
        n*=x*x-y*y;
    }
    return n;
}
struct Node{
    int depth=0;
    int child[2]={-1,-1};
    std::vector<int> endings;
    std::vector<U64> state;
    std::vector<int> active_words;
};
struct Info{int p;std::vector<std::array<std::vector<U64>,2>> mask;};

struct Sieve{
    int B,words;std::vector<int> AA,PP;
    std::vector<Info> info;
    std::vector<Node> nodes;
    int roots[2];
    U64 total_candidate_pairs=0,primitive_candidates=0,accepted=0,
        zero_states=0,nonzero_states=0;
    std::vector<std::array<long long,4>> hits;

    explicit Sieve(int B,std::vector<int> A):B(B),words((B+64)/64),AA(std::move(A)){
        for(int p=83;int(PP.size())<PCOUNT;++p)if(prime(p))PP.push_back(p);
        std::cout<<"primes:";for(int p:PP)std::cout<<' '<<p;std::cout<<"\n";
        // 24 primes; all exceed |A|<=80 and avoid branch discriminant 2*3*5*7.
        for(int p:PP){
            Info item;item.p=p;item.mask.resize(p);
            std::vector<int> square(p);
            for(int t=0;t<p;t++)square[t]=ls(t,p);
            const int c3=6%p;
            for(int b0=0;b0<p;b0++){
                std::array<std::vector<bool>,2> allow;
                for(int z=0;z<2;z++)allow[z].resize(p);
                for(int a0=0;a0<p;a0++){
                    long long s=1;
                    for(int r:std::array<int,3>{42,10,3}){
                        long long x=1LL*c3*a0,y=1LL*r*b0;
                        s=s*((x*x-y*y)%p)%p;
                    }
                    int L=square[(s+p)%p];
                    allow[0][a0]=(L>=0);
                    allow[1][a0]=(L<=0);
                }
                for(int sign=0;sign<2;sign++){
                    auto&out=item.mask[b0][sign];out.assign(words,0);
                    for(int a=0;a<=B;a++)if(allow[sign][a%p])out[a>>6]|=U64(1)<<(a&63);
                }
            }
            info.push_back(std::move(item));
        }
        // Root node 0 positive A, root node 1 negative A.
        roots[0]=0;roots[1]=1;
        nodes.resize(2);
        for(int i=0;i<2;i++){nodes[i].depth=0;nodes[i].state.assign(words,0);}
        for(int A:AA){
            int j=(A<0)?1:0;
            for(int d=0;d<PCOUNT;d++){
                int bit=(ls(A,PP[d])<0)?1:0;
                if(nodes[j].child[bit]<0){
                    int k=nodes.size();nodes[j].child[bit]=k;
                    nodes.emplace_back();nodes.back().depth=d+1;
                    nodes.back().state.assign(words,0);
                }
                j=nodes[j].child[bit];
            }
            nodes[j].endings.push_back(A);
        }
        std::cout<<"trie nodes "<<nodes.size()<<" for "<<AA.size()<<" A values; mask data bytes approx "
                 <<(size_t(words)*8*2*std::accumulate(PP.begin(),PP.end(),0))<<"\n";
    }
    void interval(Node&node,int lo,int hi){
        auto&state=node.state;
        auto&active=node.active_words;
        active.clear();
        if(lo>hi)return;
        int wlo=lo>>6, whi=hi>>6;
        for(int w=wlo;w<=whi;w++){
            U64 value=~U64(0);
            if(w==wlo)value&=(~U64(0)) << (lo&63);
            if(w==whi)value&=(hi&63)==63 ? ~U64(0) : ((U64(1)<<((hi&63)+1))-1);
            state[w]=value;
            if(value)active.push_back(w);
        }
    }
    void leaf(int k,int b){
        for(int A:nodes[k].endings){
            for(int w:nodes[k].active_words){
                U64 s=nodes[k].state[w];
                while(s){
                    int bit=__builtin_ctzll(s);s&=s-1;
                    int a=(w<<6)+bit;
                    if(a>B||a<1||a>b||2*a==b)continue;
                    ++total_candidate_pairs;
                    if(std::gcd(a,b)!=1)continue;
                    ++primitive_candidates;
                    I128 N=sexticN(a,b);
                    assert(N!=0);
                    assert((A>0)==(N>0));
                    if(N%A)continue;
                    I128 v=N/A;
                    if(v<0)continue;
                    U64 rr=root128(U128(v));
                    if(U128(rr)*rr==U128(v)){
                        ++accepted;
                        hits.push_back({A,a,b,(long long)rr});
                        std::cout<<"NONBRANCH: A="<<A<<" w="<<a<<'/'<<b
                                 <<" z="<<6LL*a<<'/'<<b<<" sqrt(N/A)="<<rr<<"\n";
                    }
                }
            }
        }
    }
    void descend(int k,int b){
        int depth=nodes[k].depth;
        if(depth==PCOUNT){leaf(k,b);return;}
        const auto& d=info[depth];
        const int rem=b%d.p;
        for(int bit=0;bit<=1;bit++){
            int child=nodes[k].child[bit];
            if(child<0)continue;
            const auto& src=nodes[k].state;
            const auto& srcactive=nodes[k].active_words;
            auto& dst=nodes[child].state;
            auto& dstactive=nodes[child].active_words;
            const auto& mask=d.mask[rem][bit];
            dstactive.clear();
            for(int w:srcactive){
                U64 z=src[w]&mask[w];
                if(z){dst[w]=z;dstactive.push_back(w);}
            }
            if(!dstactive.empty()){++nonzero_states;descend(child,b);}
            else ++zero_states;
        }
    }
    void run(int bstart,int bend){
        assert(bstart>=1 && bstart<=bend && bend<=B);
        for(int b=bstart;b<=bend;b++){
            int floor=b/2;
            // A positive: 2a>b; A negative: 0<2a<b.
            interval(nodes[roots[0]],floor+1,b);
            interval(nodes[roots[1]],1,(b-1)/2);
            descend(roots[0],b);
            descend(roots[1],b);
            if(b%10000==0)std::cout<<"completed denominator "<<b<<" / "<<B<<"\n";
        }
        std::cout<<"RESULT B="<<B<<" bstart="<<bstart<<" bend="<<bend<<" A="<<AA.size()
                 <<" terminal_pairs="<<total_candidate_pairs
                 <<" gcd_primitive="<<primitive_candidates
                 <<" rational_nonbranch="<<accepted
                 <<" trie_active="<<nonzero_states
                 <<" trie_empty="<<zero_states<<"\n";
    }
};

int main(int argc,char**argv){
    int B=argc>=2?std::stoi(argv[1]):1000;
    std::string f=argc>=3?argv[2]:"q7_rankone_cases.txt";
    std::ifstream in(f);if(!in){std::cerr<<"missing "<<f<<"\n";return 2;}
    std::vector<int> A;int a;
    while(in>>a){assert(a && std::abs(a)<=80);A.push_back(a);}
    assert(!A.empty());
    int bstart=argc>=4?std::stoi(argv[3]):1;
    int bend=argc>=5?std::stoi(argv[4]):B;
    Sieve job(B,A);job.run(bstart,bend);
}