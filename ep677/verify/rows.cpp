// Independent implementation. Group lattice points by the determinant
// with a continued-fraction convergent; no first-return walk.
#include <gmpxx.h>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <utility>
#include <vector>
#include <array>
using Z=mpz_class;
using I=__int128_t;
using U=__uint128_t;
using N=unsigned long;
static_assert(sizeof(N)==8);
constexpr I scale=I(1)<<96;
constexpr int precision=160;
const Z unit=Z(1)<<precision;
int length;
N total,slender,modular,exact,byTwo;
constexpr int prime=1000003;
std::vector<N> product;
struct Choice {N a,b; Z factor;};
std::vector<std::vector<Choice>> options;

Z block(N n){
    Z r=1;
    for(int i=0;i<length;++i)r*=n+1+i;
    return r;
}
// The defect at a prime is obtained directly by summing the valuations
// of the entries and subtracting their maximum.
int loss(N n,N p){
    int sum=0,mx=0;
    for(int j=1;j<=length;++j){
        int e=0; for(N v=n+j;v%p==0;v/=p)++e;
        sum+=e; if(e>mx)mx=e;
    }
    return sum-mx;
}
int val(N v,N p){int e=0;while(v%p==0){++e;v/=p;}return e;}
int losses[64];
void test(N x,N d,N a,N b,int e2) {
    if(d<N(length))return;
    ++slender;
    N n=(x-1-length)>>1;
    N m=n+d;
    if(losses[m%64]-losses[n%64]!=e2)return;
    ++byTwo;
    if((a%prime*product[m%prime])%prime!=(b%prime*product[n%prime])%prime)return;
    ++modular;
    if(a*block(m)!=b*block(n))return;
    ++exact;
    for(int p=2;p<length;++p){
        bool pr=true;
        for(int i=2;i<p;++i)if(p%i==0) pr=false;
        if(pr && loss(m,p)-loss(n,p)!=val(b,p)-val(a,p))return;
    }
    std::cerr<<"FOUND "<<length<<" "<<n<<" "<<m<<std::endl; std::exit(1);
}
I down(I r,I s){ assert(s>0);return r<0 ? -((-r+s-1)/s) : r/s; }
I up(I r,I s){return -down(-r,s);}
// Return floor(2^96 alpha) from a downward scaled product, certifying
// the endpoints by exact powering if rounding might change the floor.
I scaled(N a,N b,const Z& z){
    Z u=z>>(precision-96), v=(z+2048)>>(precision-96);
    if(u!=v){
        assert(v==u+1);
        Z power;
        mpz_pow_ui(power.get_mpz_t(),v.get_mpz_t(),length);
        if(power*a<=(Z(b)<<(96*length))) u=v;
    }
    assert(u>=(Z(1)<<96) && u<(Z(3)<<96));
    N low=u.get_ui(); Z high=u>>64;
    return I(high.get_ui())*(I(1)<<64)+low;
}
void process(N a,N b,const Z& z){
    if(b<=a)return;
    ++total;
    I t=(scaled(a,b,z)-scale)/2+1;
    assert(t>0 && t<scale);
    N v=(1ul<<19)+N(t/(I(1)<<76));
    N C=N(length*length-1)*(v*v-(1ul<<38))/(12*v*(1ul<<19));
    I low=I(C?C-1:0)*scale, high=I(C+2)*scale;
    int e2=val(b,2)-val(a,2);
    // Current and preceding convergents (p/q, p0/q0), and signed errors.
    N p=0,q=1,p0=1,q0=0;
    I err=t,prev=-scale;
    for(int j=12;j<43;++j){
        N L=1ul<<j;
        while(err!=0){
            I u=-prev/err;
            if(u>I((L-q0)/q))break;
            I r=prev+err*u;
            prev=err;err=r;
            N h=p0+p*N(u);p0=p;p=h;
            h=q0+q*N(u);q0=q;q=h;
        }
        assert(-scale<=err*L && err*L<=scale);
        // The index r=p*x-q*d has q*w=err*x+r*scale.
        I A=q*(low>>(j+1)),B=q*(high>>j);
        I E=err*L;
        int r1=int(up(A-std::max(E,E+E),scale));
        int r2=int(down(B-std::min(E,E+E),scale));
        I det=I(p)*q0-I(p0)*q;assert(det==1 || det==-1);
        N inv=det==1?q0%q:(q-q0)%q;
        I y=I(inv)*r1-L;
        N base=L+N(y%q+q)%q;
        for(int r=r1;r<=r2;++r){
            N start=base,end=2*L;
            base+=inv;if(base>=L+q)base-=q;
            I c=I(r)*scale;
            // Clip unusually long progressions using the two strip boundaries.
            if(L>64*q && err!=0){
                I l=err>0?up(A-c,err):up(c-B,-err);
                I h=err>0?down(B-c,err):down(c-A,-err);
                if(l>=end || h<start)continue;
                if(l>start)start+=N(up(l-start,q))*q;
                if(h<I(end))end=N(h+1);
            }
            if(q%2==0 && (start+length)%2==0)continue;
            if((start+length)%2==0)start+=q;
            const N step=q*(1+q%2);
            for(N x=start;x<end;x+=step){
                I rem=err*x+c;
                if(rem<A || rem>B) continue;
                // U multiplication wraps modulo 2^128; only its low 96 bits are used.
                I w=I((U(t)*U(x))&U(scale-1));
                if(w*x<low || w*x>high)continue;
                I D=I(x)*p-r;
                assert(D>=0 && D%q==0);
                test(x,N(D/q),a,b,e2);
            }
        }
    }
}
void visit(size_t i,N a,N b,const Z& z){
    if(i==options.size()){process(a,b,z);return;}
    for(const auto& c:options[i]){
        assert(a<=~N(0)/c.a && b<=~N(0)/c.b);
        visit(i+1,a*c.a,b*c.b,(z*c.factor)>>precision);
    }
}
Z floorRoot(N a,N b){
    // Bisection, deliberately not mpz_root.
    Z right=Z(b)<<(precision*length);
    Z lo=0,hi=3*unit,w;
    while(hi-lo>1) {
        Z mid=(lo+hi)/2;
        mpz_pow_ui(w.get_mpz_t(),mid.get_mpz_t(),length);
        if(w*a<=right)lo=mid;else hi=mid;
    }
    return lo;
}
void shortBlocks(){
    // Prime-exponent vectors across all short blocks, built by factorisation.
    const int stop=3*2048, maxN=stop+length;
    std::vector<int> primes;
    std::vector<std::vector<std::pair<int,int>>> f(maxN+1);
    for(int i=2;i<=maxN;++i)if(f[i].empty()){
        for(int j=i;j<=maxN;j+=i)f[j].push_back({int(primes.size()),val(j,i)});
        primes.push_back(i);
    }
    std::map<std::vector<unsigned char>,N> seen;
    for(N i=1;i<stop;++i) {
        std::vector<unsigned char> sig(primes.size());
        for(int j=1;j<=length;++j)
            for(auto [p,e]:f[i+j])sig[p]=std::max(int(sig[p]),e);
        auto [it,added]=seen.emplace(sig,i);
        if(!added && i-it->second>=N(length))std::abort();
    }
}
void execute(){
    assert(length>=5 && length<=48);
    total=slender=modular=exact=byTwo=0;
    shortBlocks();
    for(int i=0;i<64;++i)losses[i]=loss(i,2);
    product.assign(prime,1);
    for(int i=1;i<=length;++i)
        for(int j=0;j<prime;++j)product[j]=product[j]*(j+i)%prime;
    Z M=1;
    for(int i=2;i<=length;++i){
        N rem=mpz_fdiv_ui(M.get_mpz_t(),i);
        M*=N(i)/std::gcd(N(i),rem);
    }
    M/=length;
    Z ceiling;mpz_ui_pow_ui(ceiling.get_mpz_t(),3,length);assert(M<ceiling);
    options.clear();
    for(N p=2;p<=N(length);++p) if(M%p==0){
        std::vector<Choice> group={{1,1,unit}};
        N v=1;
        while(M%p==0){
            M/=p;v*=p;
            group.push_back({v,1,floorRoot(v,1)});
            group.push_back({1,v,floorRoot(1,v)});
        }
        options.push_back(group);
    }
    assert(M==1 && options.size()<24);
    visit(0,1,1,unit);
    std::cout<<length<<" "<<total<<" "<<slender<<" "<<byTwo<<" "<<modular<<" "<<exact<<" 0"<<std::endl;
}
int main(int argc,char**argv){
    assert(argc==3);
    std::cout<<"k ratios thin dyadic mod_hits product_equal collisions"<<std::endl;
    for(length=std::atoi(argv[1]);length<=std::atoi(argv[2]);++length)execute();
}
