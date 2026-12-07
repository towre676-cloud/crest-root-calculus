#include <iostream>
#include <cmath>
#include <numeric>
#include <vector>
#include <algorithm>
#include <string>
using namespace std; using i128=__int128_t; using ll=long long;
string out(i128 a){if(!a)return "0";string s;while(a){s+=char('0'+a%10);a/=10;}reverse(s.begin(),s.end());return s;}
ll mod(ll a,int p){return (a%p+p)%p;}
int main(int argc,char**argv){ll e[3]={stoll(argv[1]),stoll(argv[2]),stoll(argv[3])};sort(e,e+3);ll maxa=stoll(argv[4]);int maxb=stoi(argv[5]); vector<int> primes={64,63,65,11,17,19,23,29,31};vector<vector<bool>> sq;for(int p:primes){vector<bool> z(p);for(int a=0;a<p;a++)z[a*a%p]=true;sq.push_back(z);}for(int b=1;b<=maxb;b++){ll b2=(ll)b*b;vector<vector<bool>> ok;for(int j=0;j<(int)primes.size();j++){int p=primes[j];vector<bool> z(p);for(int i=0;i<p;i++){ll n=1;for(int k=0;k<3;k++)n=n*mod(i-mod(e[k],p)*mod(b2,p),p)%p;z[i]=sq[j][n];}ok.push_back(z);}for(int part=0;part<2;part++){ll lo=part?max(0LL,e[2]*b2):e[0]*b2;ll hi=part?maxa:min(e[1]*b2,maxa);if(part&&e[2]<0)lo=e[2]*b2;for(ll a=lo;a<=hi;a++){if(!ok[0][mod(a,primes[0])])continue;bool good=true;for(int j=1;j<(int)primes.size();j++)if(!ok[j][mod(a,primes[j])]){good=false;break;}if(!good||gcd(abs(a),(ll)b)!=1)continue;i128 n=(i128)(a-e[0]*b2)*(a-e[1]*b2)*(a-e[2]*b2);if(n<=0)continue;i128 y=sqrtl((long double)n);while(y*y<n)y++;while(y*y>n)y--;if(y*y==n)cout<<a<<" "<<b<<" "<<out(y)<<"\n";}}}}
