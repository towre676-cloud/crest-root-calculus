#include <iostream>
#include <cmath>
#include <numeric>
#include <cstdint>
using namespace std;
bool sq(int64_t n){if(n<0)return false;int64_t r=sqrtl((long double)n);while(r*r<n)++r;while(r*r>n)--r;return r*r==n;}
int main(int argc,char**argv){int64_t B=argc>1?stoll(argv[1]):200000;const int64_t M=161051;int64_t count=0,first=0,second=0,found=0;for(int64_t n=2;n<=B;n+=4){if(n%11==0)continue;for(auto r:{101293LL,59758LL}){int64_t lo=(r*n)%M;if(!lo)lo=M;if(lo%2==0)lo+=M;for(int64_t m=lo;m*m<2*n*n;m+=2*M){if(18*m*m<=n*n||gcd(m,n)!=1)continue;++count;int64_t A=25*n*n-2*m*m,Bb=18*m*m-n*n,C=4*n*n-2*m*m;if(A%2||!sq(A/2))continue;++first;if(Bb%14||!sq(Bb/14))continue;++second;if(C%14||!sq(C/14))continue;++found;cout<<"point "<<m<<"/"<<n<<endl;}}}cout<<"denominator bound "<<B<<" candidates "<<count<<" first square "<<first<<" first two "<<second<<" found "<<found<<endl;}
