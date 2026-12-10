// SECOND implementation: no trie, independent direct A-by-A bitset filtering,
// using boost::multiprecision exact integer arithmetic for the final square test.
// Proves no primitive fraction in S3 fundamental domain with b <= 52129
// solves any of the 46 rank-one q5 genus-two twists.
#include <algorithm>
#include <array>
#include <boost/multiprecision/cpp_int.hpp>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <cmath>
#include <cassert>
using boost::multiprecision::cpp_int;
using U64=uint64_t;
int powmod(int x,int e,int p){int z=1;for(;e;e>>=1,x=(long long)x*x%p)if(e&1)z=(long long)z*x%p;return z;}
int quadratic_character(int v,int p){v%=p;if(v<0)v+=p;if(!v)return 0;return powmod(v,(p-1)/2,p)==1?1:-1;}
int main(int argc,char**argv){
    int B=argc>1?std::stoi(argv[1]):52129;
    std::ifstream input(argc>2?argv[2]:"q5_rankone_cases.txt");
    std::vector<int> twists;int tmp;
    while(input>>tmp){assert(std::abs(tmp)<=80 && tmp!=0);twists.push_back(tmp);}
    assert(twists.size()==46);
    const std::vector<int> primes={83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199};
    int words=B/64+1;
    // masks[ell_idx][ b mod ell][ A quadratic nonresidue?] -> allowed a
    std::vector<std::vector<std::array<std::vector<U64>,2>>> masks(primes.size());
    for(size_t j=0;j<primes.size();++j){
        int p=primes[j];masks[j].resize(p);
        std::vector<int> chi(p);
        for(int x=0;x<p;x++)chi[x]=quadratic_character(x,p);
        for(int b=0;b<p;b++){
            std::array<std::vector<uint8_t>,2> residues;
            for(int s=0;s<2;s++)residues[s].assign(p,0);
            for(int a=0;a<p;a++){
                int v=1;
                for(int r:std::array<int,3>{15,6,1}){
                    long long ua=3LL*a,rb=1LL*r*b;
                    int diff=(ua*ua-rb*rb)%p;if(diff<0)diff+=p;
                    v=(long long)v*diff%p;
                }
                for(int s=0;s<2;s++)residues[s][a] = chi[v]==0 || chi[v]==(s==0?1:-1);
            }
            for(int s=0;s<2;s++){
                auto& bits=masks[j][b][s];bits.assign(words,0);
                for(int a=0;a<=B;a++)if(residues[s][a%p])bits[a/64]|=1ULL<<(a%64);
            }
        }
    }
    std::vector<U64> state(words);long long survivors=0,primitive=0,hits=0;
    for(int A:twists){
        int chars[24];for(int j=0;j<24;j++)chars[j]=(quadratic_character(A,primes[j])==-1);
        for(int b=1;b<=B;b++){
            int lo=(A>0?b/3+1:1);
            int hi=(A>0?b:(b-1)/3);
            if(lo>hi)continue;
            std::fill(state.begin(),state.end(),0);
            for(int w=lo/64;w<=hi/64;w++){
                int start=std::max(lo,w*64),end=std::min(hi,w*64+63);
                U64 left=~U64(0)<<(start%64);
                U64 right=(end%64==63)?~U64(0):((U64(1)<<(end%64+1))-1);
                state[w]=left&right;
            }
            for(size_t j=0;j<primes.size();j++){
                const auto& filter=masks[j][b%primes[j]][chars[j]];
                bool any=false;
                for(int w=0;w<words;w++){
                    state[w]&=filter[w];any|=state[w]!=0;
                }
                if(!any)break;
            }
            for(int w=0;w<words;w++){
                for(U64 v=state[w];v;v&=v-1){
                    int a=w*64+__builtin_ctzll(v);
                    assert(a>=lo && a<=hi && 3*a!=b);
                    survivors++;
                    if(std::gcd(a,b)!=1)continue;
                    primitive++;
                    // Recompute with arbitrary-precision multiprecision, independently
                    // of the signed-128-bit arithmetic of the primary verifier.
                    cpp_int N=1;
                    for(int r:std::array<int,3>{15,6,1}){
                        cpp_int x=cpp_int(3)*a, y=cpp_int(r)*b;
                        N*=x*x-y*y;
                    }
                    assert(N!=0 && (N>0)==(A>0));
                    if(N % A)continue;
                    cpp_int k=N/A;
                    if(k<0)continue;
                    cpp_int root=sqrt(k);
                    if(root*root==k){
                        hits++;
                        std::cout<<"NONBRANCH A="<<A<<" a="<<a<<" b="<<b<<"\n";
                    }
                }
            }
        }
        std::cout<<"finished A="<<A<<"\n";
    }
    std::cout<<"INDEPENDENT RESULT B="<<B<<" A="<<twists.size()<<" terminal_pairs="<<survivors
             <<" gcd_primitive="<<primitive<<" rational_nonbranch="<<hits<<"\n";
    return 0;
}