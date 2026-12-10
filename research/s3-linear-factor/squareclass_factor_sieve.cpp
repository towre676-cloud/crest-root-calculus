/*
 Certified squareclass-factorized search for S3 genus-two twists.

 Given an external proved stopping bound B for the normalized abscissa w=a/b
 with 0<a<=b<=B, gcd(a,b)=1, this enumerates EVERY possible nonbranch
 C_A rational point, using six primitive linear factors L_i=alpha_i*a +/-beta_i*b.
 It assumes A is signed squarefree and |A|<=80 (input validates).

 For any p outside the determinants of the six primitive factors and supp(A),
 p divides at most one L_i, and v_p(L_i) is even when the product is A*square.
 Hence L_i must be signed squarefree divisor of P(S union supp(A)) times square.
 Enumerating two opposite factors produces candidates in ~O(B) rather than
 B^2, followed by necessary finite-field Legendre and exact square checks.

 Command: ./squareclass_factor_sieve B cases.txt m r1 r2 r3 [firstA lastA]
 A range is a half-open index interval of the sorted case list to shard.
 The maximal 2*alpha*beta with beta>alpha selects the factor pair.
 Dependencies: C++17, Boost cpp_int.  No PARI/Sage or external search.
*/
#include <algorithm>
#include <array>
#include <boost/multiprecision/cpp_int.hpp>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using boost::multiprecision::cpp_int;
using ll=long long;

int legendre_pow(int x,int p){x=(x%p+p)%p;if(!x)return 0;int exp=(p-1)/2;ll b=x,r=1;for(;exp;exp>>=1,b=b*b%p)if(exp&1)r=r*b%p;return r==1?1:-1;}
bool is_prime(int p){for(int d=2;d*d<=p;d++)if(p%d==0)return false;return p>=2;}
vector<int> prime_factors(ll n){n=llabs(n);vector<int> out;for(ll p=2;p*p<=n;p++){if(n%p)continue;out.push_back((int)p);while(n%p==0)n/=p;}if(n>1)out.push_back((int)n);return out;}
bool squarefree(int n){for(int p:prime_factors(n))if(n%(p*p)==0)return false;return true;}
ll floor_sqrt(ll n){ll x=sqrtl(n);while((x+1)*(x+1)<=n)x++;while(x*x>n)x--;return x;}

struct Pair {int a,b;};
struct FinitePrime {
 int p,legendreA;
 vector<int8_t> signs;
 int8_t at(ll a,ll b)const{return signs[(a%p)*p+(b%p)];}
};

void square_supported_rec(const vector<int>&primes,int j,ll delta,ll maxN,vector<ll>&out){
 if(j==(int)primes.size()){
   const ll limit=maxN/delta;
   for(ll k=1;k<=floor_sqrt(limit);k++)out.push_back(delta*k*k);
   return;
 }
 square_supported_rec(primes,j+1,delta,maxN,out);
 if(delta<=maxN/primes[j])square_supported_rec(primes,j+1,delta*primes[j],maxN,out);
}
vector<ll> square_supported(ll maxN,const vector<int>&primes){
 vector<ll> out;
 square_supported_rec(primes,0,1,maxN,out);
 sort(out.begin(),out.end());
 // A positive integer has unique signed squarefree kernel, so no duplicates.
 if(unique(out.begin(),out.end())!=out.end())throw runtime_error("duplicate squarefree representations");
 return out;
}

struct Search{
 ll B;int m,r[3],coef[3][2],sel,alpha,beta,modulus;
 vector<int> primes,bad,A;
 ll total_pairs=0,sign_pass=0,local_pass=0,primitive=0,exact=0,hits=0;
 Search(ll b,int m_,const array<int,3>&rr,vector<int> aa,int forced_pair=-1):B(b),m(m_),A(move(aa)){
   assert(B>0 && m>0 && !A.empty());
   assert(rr[0]>m && rr[1]>m && rr[2]<m);
   for(int i=0;i<3;i++){
     r[i]=rr[i];int g=gcd(m,r[i]);
     coef[i][0]=m/g;coef[i][1]=r[i]/g;
     assert(gcd(coef[i][0],coef[i][1])==1);
   }
   // Every primitive pair has a well-defined finite set of possible bad primes.
   for(int i=0;i<3;i++)for(int j=0;j<3;j++){
      for(int si:{-1,1})for(int sj:{-1,1}){
       if(i==j&&si==sj)continue;
       ll det=1LL*coef[i][0]*sj*coef[j][1] -1LL*coef[j][0]*si*coef[i][1];
       assert(det!=0);
       for(int p:prime_factors(det))bad.push_back(p);
      }
   }
   sort(bad.begin(),bad.end());bad.erase(unique(bad.begin(),bad.end()),bad.end());
   sel=-1;ll maxdet=0;
   for(int i=0;i<3;i++){
    int x=coef[i][0],y=coef[i][1];
    if(y>x && 2LL*x*y>maxdet){sel=i;maxdet=2LL*x*y;}
   }
   if(forced_pair>=0)sel=forced_pair;
   if(sel<0||sel>2||coef[sel][1]<=coef[sel][0])throw runtime_error("Invalid factor pair or chart");
   alpha=coef[sel][0];beta=coef[sel][1];modulus=2*alpha*beta;
   for(int a:A){assert(a&&abs(a)<=80&&squarefree(a));}
   cout<<"CASE B="<<B<<" m="<<m<<" roots="<<r[0]<<','<<r[1]<<','<<r[2]
       <<" twists="<<A.size()<<" selected="<<sel<<" primitive_pair=("<<alpha<<","<<beta
       <<") mod="<<modulus<<" bad_primes=";
   for(int p:bad) cout<<p<<',';
   cout<<"\n"<<flush;
   // every p used in the local sieve has good reduction and p>|A|.
   for(int p=83;primes.size()<24;p++)if(is_prime(p)){
     if(m%p==0||any_of(r,r+3,[&](int v){return v%p==0;}))continue;
     bool good=true;
     for(int i=0;i<3;i++)for(int j=0;j<i;j++)if((1LL*r[i]*r[i]-1LL*r[j]*r[j])%p==0)good=false;
     if(!good)continue;
     primes.push_back(p);
   }
 }
 vector<FinitePrime> prep(int twist){
   vector<FinitePrime>out;
   for(int p:primes){
     FinitePrime v;v.p=p;v.legendreA=legendre_pow(twist,p);
     assert(v.legendreA!=0);
     v.signs.resize(p*p);
     vector<int> qchar(p);for(int k=0;k<p;k++)qchar[k]=legendre_pow(k,p);
     for(int a=0;a<p;a++)for(int b=0;b<p;b++){
       int x=1;
       for(int i=0;i<3;i++){
         ll xx=1LL*coef[i][0]*a%p,yy=1LL*coef[i][1]*b%p;
         ll term=(xx*xx-yy*yy)%p;if(term<0)term+=p;
         x=(x*term)%p;
       }
       v.signs[a*p+b]=qchar[x];
     }
     out.push_back(move(v));
   }
   return out;
 }
 cpp_int sextic(ll a,ll b){
   cpp_int N=1;
   for(int i=0;i<3;i++){
     cpp_int x=cpp_int(coef[i][0])*a,y=cpp_int(coef[i][1])*b;
     N*=(x*x-y*y);
   }
   return N;
 }
 void twist(int Avalue){
   vector<int> allowed=bad;
   for(int p:prime_factors(Avalue))allowed.push_back(p);
   sort(allowed.begin(),allowed.end());allowed.erase(unique(allowed.begin(),allowed.end()),allowed.end());
   vector<ll> xs=square_supported((ll)beta*B,allowed);
   vector<ll> vs=square_supported((ll)(alpha+beta)*B,allowed);
   vector<vector<ll>> bucket(modulus);
   for(ll v:vs)bucket[v%modulus].push_back(v);
   // v-x must be divisible by 2alpha; v+x by 2beta.
   vector<int> rem(modulus,-1);
   for(int x=0;x<modulus;x++)for(int v=0;v<modulus;v++)
      if((v-x)%(2*alpha)==0&&(v+x)%(2*beta)==0){
        if(rem[x]!=-1)throw runtime_error("unexpected CRT ambiguity");
        rem[x]=v;
      }
   assert(all_of(rem.begin(),rem.end(),[](int x){return x>=0;}));
   const auto local=prep(Avalue);
   ll count_pairs=0, count_sign=0, count_mod=0, count_prim=0, count_exact=0,count_hits=0;
   for(ll x:xs){
     ll lower=x+1;
     ll upper=min(((ll)(beta+alpha)*x)/(beta-alpha),2LL*beta*B-x);
     if(lower>upper)continue;
     auto&vec=bucket[rem[x%modulus]];
     auto it=lower_bound(vec.begin(),vec.end(),lower);
     for(;it!=vec.end() && *it<=upper;++it){
       ll v=*it;
       count_pairs++;
       const ll a=(v-x)/(2*alpha),b=(v+x)/(2*beta);
       assert(a>0&&a<=b&&b<=B);
       // For all these S3 real fundamental charts, exactly one small branch
       // factor changes sign on 0<w<=1 (others have root>b bound).
       if(1LL*m*a==1LL*r[2]*b)continue; // known branch point, not counted
       const bool signpositive=(1LL*m*a > 1LL*r[2]*b);
       if(signpositive != (Avalue>0))continue;
       count_sign++;
       bool okay=true;
       for(const auto &d:local){
         int c=d.at(a,b);if(c && c!=d.legendreA){okay=false;break;}
       }
       if(!okay)continue;
       count_mod++;
       if(gcd(a,b)!=1)continue;
       count_prim++;
       cout<<"SURVIVOR A="<<Avalue<<" a="<<a<<" b="<<b<<" selected_pair="<<sel<<"\n"<<flush;
       const cpp_int N=sextic(a,b);
       assert(N!=0 && ((N>0)==(Avalue>0)));
       if(N%Avalue!=0)continue;
       const cpp_int w=N/Avalue;
       assert(w>0);
       const cpp_int root=sqrt(w);
       count_exact++;
       if(root*root==w){
         ++count_hits;
         cout<<"NONBRANCH A="<<Avalue<<" a="<<a<<" b="<<b<<" sqrt="<<root<<"\n"<<flush;
       }
     }
   }
   total_pairs+=count_pairs;sign_pass+=count_sign;local_pass+=count_mod;
   primitive+=count_prim;exact+=count_exact;hits+=count_hits;
   cout<<"TWIST A="<<Avalue<<" x_list="<<xs.size()<<" v_list="<<vs.size()
       <<" pair_congruence="<<count_pairs<<" sign="<<count_sign
       <<" local_pass="<<count_mod<<" primitive="<<count_prim
       <<" exact_squares="<<count_exact<<" hits="<<count_hits<<"\n"<<flush;
 }
 void run(int start,int end){
   assert(start>=0 && start<end && end<=(int)A.size());
   for(int k=start;k<end;k++)twist(A[k]);
   cout<<"RESULT B="<<B<<" index_start="<<start<<" index_end="<<end
       <<" A="<<(end-start)<<" pair_congruence="<<total_pairs
       <<" sign="<<sign_pass<<" local_pass="<<local_pass
       <<" primitive="<<primitive<<" exact_squares="<<exact
       <<" rational_nonbranch="<<hits<<"\n"<<flush;
 }
};
int main(int argc,char**argv){
 if(argc<7||argc>10){cerr<<"usage: squareclass_factor_sieve B cases.txt m r1 r2 r3 [start end pairindex]\n";return 2;}
 ll B=stoll(argv[1]);int m=stoi(argv[3]);array<int,3>r={stoi(argv[4]),stoi(argv[5]),stoi(argv[6])};
 ifstream f(argv[2]);if(!f){cerr<<"cannot open case list\n";return 2;}
 vector<int>A;int a;while(f>>a)A.push_back(a);
 int start=argc>=8?stoi(argv[7]):0,end=argc>=9?stoi(argv[8]):(int)A.size();
 int forced_pair=argc>=10?stoi(argv[9]):-1;
 Search job(B,m,r,A,forced_pair);job.run(start,end);
}
