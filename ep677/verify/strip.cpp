#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
#include <map>
#include <gmpxx.h>

// Exact upper dyadic slope and successive first returns to a horizontal strip.
// Coordinates (x,d), d=m-n, x=2n+k+1. Nothing in this file uses floating point.
using namespace std;
using u64=uint64_t;
using u128=__uint128_t;
static_assert(sizeof(unsigned long)==8);
constexpr int F=96, top=43, bot=12;
constexpr u128 S=u128(1)<<F;
constexpr u64 LIMIT=u64(1)<<top;
constexpr int P=65521;
static uint32_t residues[P];
static int k;
static vector<pair<int,int>> factors;
static u64 num,den,ratios,visits,thin,passed,checks,small;
static int exp2;
static uint8_t dyad[64][64];
static mpz_class L(u64 n) {
    mpz_class z(1);
    for (int i=1;i<=k;++i) mpz_lcm_ui(z.get_mpz_t(),z.get_mpz_t(),n+i);
    return z;
}
[[noreturn]] void fail(u64 n,u64 m) {
    cerr<<"COLLISION k="<<k<<" n="<<n<<" m="<<m<<'\n'; exit(1);
}
static void small_range(){
    map<mpz_class,u64> first;
    for (u64 n=1; 2*n+k+1<3*(1u<<bot); ++n) {
        auto [it,newkey]=first.emplace(L(n),n);
        if (!newkey && 2*it->second+k+1<(1u<<bot) && n-it->second>=u64(k))
            fail(it->second,n);
        ++small;
    }
}
struct Step {u64 x,d; u128 r;};
static void cut(Step& A,const Step& B,u128 W) {
    assert(A.r>W && A.r>=B.r && B.r);
    u128 h=min(A.r/B.r,(A.r-W+B.r-1)/B.r);
    assert(h>=1 && h<=S);
    A.r-=h*B.r;
    if(h>=LIMIT) A.x=A.d=LIMIT;
    else {
        A.x=u64(min<u128>(LIMIT,A.x+h*B.x));
        A.d=u64(min<u128>(LIMIT,A.d+h*B.d));
    }
}
// Reduce at successively smaller widths. When a step reaches LIMIT its d is unused.
static void scan(u128 T) {
    assert(T>0 && T<S);
    ++ratios;
    u64 B=1u<<20, h=B+2*u64(T>>(F-20));
    u64 G=(u64(k*k-1)*(h*h-B*B))/(12*B*h);
    Step A{1,0,T},C{1,1,S-T};
    const u128 low=G>0?(G-1)*S:0, high=(G+2)*S;
    const u64 ap=den%P,bp=num%P;
    for(int j=bot;j<top;++j) {
        const u128 W=high>>j;
        const u64 lo=u64(1)<<j, hi=2*lo;
        while(max(A.r,C.r)>W && min(A.r,C.r)>0) {
            if(A.r>=C.r) cut(A,C,W); else cut(C,A,W);
        }
        assert(A.r+C.r>W);
        u64 x=0,d=0; u128 w=0;
        // If one remainder vanishes, only the pure step of remainder 0 can occur.
        for(;;){
            if(w+A.r<=W){ x+=A.x; d+=A.d; w+=A.r; }
            else if(w>=C.r){ x+=C.x; d+=C.d; w-=C.r; }
            else {x+=A.x+C.x; d+=A.d+C.d; w=w+A.r-C.r;}
            if(x>=hi)break;
            if(x<lo || ((x^u64(k+1))&1) || d<u64(k))continue;
            ++visits;
            if(x*w<low || x*w>high)continue;
            ++thin;
            u64 n=(x-k-1)/2,m=n+d;
            if(int(dyad[n&63][m&63])!=exp2+8) continue;
            ++passed;
            if((ap*residues[m%P])%P!=(bp*residues[n%P])%P)continue;
            ++checks;
            if(L(n)==L(m))fail(n,m);
        }
    }
}
static void ratio(u64 a,u64 b) {
    if(b<=a) return;
    den=a;num=b;
    mpz_class z=b;
    z<<=F*k;
    z/=a;
    mpz_root(z.get_mpz_t(),z.get_mpz_t(),k);
    assert(mpz_size(z.get_mpz_t())==2);
    u128 v=(u128(mpz_getlimbn(z.get_mpz_t(),1))<<64)+mpz_getlimbn(z.get_mpz_t(),0);
    assert(v>=S && v<3*S-2);
    scan(((v-S)>>1)+1);
}
static void enumerate(int i,u64 a,u64 b) {
    if(i==(int)factors.size()){ratio(a,b);return;}
    auto [p,r]=factors[i];
    for(int e=-r;e<=r;++e){
        u64 x=a,y=b;
        if(p==2)exp2=e;
        for(int l=0;l<abs(e);++l){
            u64 &z=e<0?x:y;
            assert(z<=UINT64_MAX/p);
            z*=p;
        }
        enumerate(i+1,x,y);
    }
}
static void run() {
    assert(k>=5 && k<=48);
    ratios=visits=thin=passed=checks=small=0;
    exp2=0;factors.clear(); u64 ways=1; mpz_class ceiling=1;
    for(int p=2;p<k;++p) {
        bool prime=true;
        for(int t=2;t*t<=p;++t) if(p%t==0)prime=false;
        if(!prime)continue;
        int r=0;
        for(int q=p;q<k;q*=p)if(k%q){++r;ceiling*=p;}
        factors.emplace_back(p,r); ways*=2*r+1;
    }
    mpz_class three;
    mpz_ui_pow_ui(three.get_mpz_t(),3,k);
    assert(ceiling<three);
    small_range();
    for(int n=0;n<P;++n){
        u64 t=1; for(int i=1;i<=k;++i)t=t*(n+i)%P;
        residues[n]=t;
    }
    for(int i=0;i<64;++i)for(int j=0;j<64;++j) {
        int c=8;
        for(int q=2;q<=k;q*=2) c+=(j+k)/q-j/q-(i+k)/q+i/q;
        dyad[i][j]=c;
    }
    enumerate(0,1,1);
    assert(ratios==ways/2);
    cout<<k<<' '<<ratios<<' '<<small<<' '<<visits<<' '<<thin<<' '<<passed<<' '<<checks<<" 0"<<endl;
}
static void test_steps(){
    for(u64 s=2;s<86;++s)for(u64 t=1;t<s;++t)for(u64 w0=0;w0<s;++w0){
        Step a{1,0,t},c{1,1,s-t};
        while(max(a.r,c.r)>w0 && min(a.r,c.r)>0) {
            if(a.r>=c.r)cut(a,c,w0);else cut(c,a,w0);
        }
        u64 x=0,d=0;u128 w=0;
        for(u64 j=1;j<=2*s;++j)if(j*t%s<=w0){
            if(w+a.r<=w0){ x+=a.x;d+=a.d;w+=a.r; }
            else if(w>=c.r){ x+=c.x;d+=c.d;w-=c.r; }
            else { x+=a.x+c.x;d+=a.d+c.d;w=w+a.r-c.r; }
            assert(x==j && w==j*t%s && d==j*t/s);
        }
    }
}
int main(int argc,char**argv){
    assert(argc==3);
    test_steps();
    cout<<"k ratios small_lcms wide thin dyadic full_lcm collisions"<<endl;
    for(k=atoi(argv[1]);k<=atoi(argv[2]);++k)run();
}
