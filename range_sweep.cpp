#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <random>
#include <vector>
#include <algorithm>
#include "fixedpoint/fixedpoint.h"
typedef int64_t i64; typedef __int128 i128;
const int K=255;
static inline i64 cdiv(i64 a,i64 b){return (a+b-1)/b;}
static inline i64 N(int k,int s){return ((i64)(2*k+1)<<(30+s))-(1LL<<30);}
static inline i64 C(int k,i64 M,int s){return cdiv((i64)(2*k+1)<<(30+s),M);}
static inline int32_t dbl(int32_t x,int32_t M,int s){return gemmlowp::RoundingDivideByPOT(gemmlowp::SaturatingRoundingDoublingHighMul(x,M),s);}
static inline int64_t sgl(int32_t x,int32_t M,int s){i64 p=(i64)x*M; i64 a=p<0?-p:p; i64 r=(a+(1LL<<(30+s)))>>(31+s); return p<0?-r:r;}
/* certificate: failing accumulator values */
std::vector<i64> cert(i64 M,int s){std::vector<i64> v;for(int k=0;k<K;k++){i64 c=C(k,M,s),x=c-1;
 if((i128)x*M>=N(k,s)) v.push_back(x); if((i128)x*M>=N(k,s)+1) v.push_back(-x);} std::sort(v.begin(),v.end());return v;}
/* multiplier-only repair */
bool repair(i64 M,int s,i64&lo,i64&hi){lo=1LL<<30;hi=2147483647;for(int k=0;k<K;k++){i64 c=C(k,M,s),n=N(k,s);
 lo=std::max(lo,cdiv(n+1,c)); if(c>1) hi=std::min(hi,(n-1)/(c-1));} return lo<=hi;}
static inline int sat(i64 v){return v>255?255:v<-255?-255:(int)v;}
/* brute force over every x that is not saturated */
std::vector<i64> brute(i64 M,int s,i64 Mk){std::vector<i64> v;i64 lim=C(K-1,M,s)+4;for(i64 x=-lim;x<=lim;x++)
 if(sat(dbl((int32_t)x,(int32_t)Mk,s))!=sat(sgl((int32_t)x,(int32_t)M,s))) v.push_back(x);return v;}
int old_main(){
 std::mt19937_64 g(1);auto rM=[&]{return (i64)((1LL<<30)+g()%(1ULL<<30));};
 /* T1: certificate and repair vs brute force */
 long n=0,bad=0,xs=0,rep=0,repbad=0,dirbad=0;
 std::vector<std::pair<i64,int>> cases;
 for(int s=1;s<=12;s++){for(int t=0;t<600;t++)cases.push_back({rM(),s});
   for(i64 M:{1LL<<30,(1LL<<30)+1,2147483647LL,2147483646LL,3LL<<29})cases.push_back({M,s});}
 for(auto&cs:cases){i64 M=cs.first;int s=cs.second;auto p=cert(M,s),b=brute(M,s,M);n++;bad+=p!=b;xs+=2*(C(K-1,M,s)+4)+1;
   for(i64 x:b)dirbad+=llabs((i64)dbl(x,M,s))-llabs(sgl(x,M,s))!=1;
   i64 lo,hi;if(repair(M,s,lo,hi)){rep++;repbad+=!brute(M,s,lo).empty()+!brute(M,s,hi).empty();}}
 printf("T1 cases=%ld cert_mismatch=%ld x_checked=%ld repairable=%ld repair_fail=%ld direction_viol=%ld\n",n,bad,xs,rep,repbad,dirbad);
 /* T2: full int32 sweep */
 for(auto cs:std::vector<std::pair<i64,int>>{{1518500250LL,7},{1073741825LL,3},{2000000011LL,10}}){i64 M=cs.first;int s=cs.second;std::vector<i64> f;
   for(i64 x=INT32_MIN;x<=INT32_MAX;x++)if(sat(dbl(x,M,s))!=sat(sgl(x,M,s)))f.push_back(x);
   printf("T2 M=%lld s=%d full2^32 fails=%zu cert=%zu equal=%d\n",(long long)M,s,f.size(),cert(M,s).size(),f==cert(M,s));}
 /* T3: statistics, soundness of 'not repairable' is by the interval argument */
 for(int s=1;s<=16;s++){int T=100000;double F=0,L=0;long z=0,r=0,rf=0;for(int t=0;t<T;t++){i64 M=rM();auto v=cert(M,s);F+=v.size();L+=2.0*K*(double)(1LL<<30)/M;i64 lo,hi;
   if(v.empty())z++; else{rf++; if(repair(M,s,lo,hi))r++;}}
   printf("T3 s=%d meanfail=%.2f predicted=%.2f zerofail=%ld repaired=%ld of %ld\n",s,F/T,L/T,z,r,rf);}
 /* T4: exhaustive necessity check of repair on small shifts: search all M' near M */
 long t4=0,t4bad=0;for(int s=1;s<=3;s++)for(int t=0;t<40;t++){i64 M=rM();i64 lo,hi;bool ok=repair(M,s,lo,hi);
   for(i64 d=-40;d<=40;d++){i64 Q=M+d;if(Q<(1LL<<30)||Q>2147483647)continue;bool e=brute(M,s,Q).empty();bool pr=ok&&Q>=lo&&Q<=hi;t4++;t4bad+=e!=pr;}}
 printf("T4 multiplier checks=%ld disagreements=%ld\n",t4,t4bad);
}
int main(){std::mt19937_64 g(2);int T=200000;
 for(int K_:{1,2,4,8,16,32,64,128,255}){long z=0,r=0;for(int t=0;t<T;t++){i64 M=(1LL<<30)+g()%(1ULL<<30);int s=8;i64 lo=1LL<<30,hi=2147483647;bool fail=false;
   for(int k=0;k<K_;k++){i64 c=C(k,M,s),n=N(k,s);if((i128)(c-1)*M>=n)fail=true;lo=std::max(lo,cdiv(n+1,c));if(c>1)hi=std::min(hi,(n-1)/(c-1));}
   if(!fail)z++;else if(lo<=hi)r++;}
  printf("T5 K=%d already_exact=%.3f%% repairable=%.3f%% total=%.3f%%\n",K_,100.0*z/T,100.0*r/T,100.0*(z+r)/T);}}
