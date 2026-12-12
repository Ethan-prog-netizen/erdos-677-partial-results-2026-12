// Inverse-slope windows in y instead of x, independent ratio construction.
#include <gmpxx.h>
#include <cassert>
#include <iostream>
#include <vector>
#include <set>
using Z=mpz_class;
using L=long;
static_assert(sizeof(L)==8);
constexpr L MOD=524287;
constexpr int F=131150;
Z powz(const Z& x,int d){Z z;mpz_pow_ui(z.get_mpz_t(),x.get_mpz_t(),d);return z;}
Z product(const Z &x,L k){
    Z v=x*x,s=(k%2?x:Z(1));
    for(L i=k-1;i>0;i-=2)s*=v-i*i;
    return s;
}
L sig[MOD];
L res(const Z& z){return mpz_fdiv_ui(z.get_mpz_t(),MOD);}
void search(L k,L a,L b){
    const Z F1=Z(1)<<F,R=Z(a)<<(k*F);
    Z z=F1;
    for(;;){
        Z t=((k-1)*z+R/(b*powz(z,k-1)))/k;
        if(t>=z)break;
        z.swap(t);
    }
    assert(b*powz(z,k)<=R && R<b*powz(z+1,k));
    Z u=z+1,v=F1;
    Z p(0),q(1),r(1),s(0);
    Z coeff=v/u,left=v%u,qp=q*coeff+s;
    L visits=0,hits=0,mx=0;
    Z D=Z(1)<<43;
    for(int j=43;j<=65537;j++,D*=2){
        while(qp<=D){
            Z pp=p*coeff+r;
            r=p;s=q;p=pp;q=qp;
            assert(left>0);
            v.swap(u);u.swap(left);
            coeff=v/u;left=v%u;qp=q*coeff+s;
        }
        Z H=D/q;
        assert(H>0 && H<(Z(1)<<35));
        L h=H.get_si();
        if(h>mx)mx=h;
        const L x=res(p),y=res(q),x0=res(r),y0=res(s);
        for(L i=h-28;i<=2*h+31;i++){
            L a0=(i*x+64*MOD-28*x0)%MOD;
            L b0=(i*y+64*MOD-28*y0)%MOD;
            for(L w=-28;w<=28;w++){
                ++visits;
                if((i||w) && (b*sig[a0]-a*sig[b0])%MOD==0){
                    Z Y=i*q+w*s;
                    if(Y>=D && Y<2*D){
                        Z X=i*p+w*r;
                        if(X>=(Z(1)<<43) && X<(Z(1)<<65537) && Y>=X+2*k){
                            ++hits;
                            if(b*product(X,k)==a*product(Y,k))std::abort();
                        }
                    }
                }
                a0+=x0;if(a0>=MOD)a0-=MOD;
                b0+=y0;if(b0>=MOD)b0-=MOD;
            }
        }
    }
    std::cout<<k<<" "<<a<<" "<<b<<" "<<visits<<" "<<hits<<" "<<mx<<" PASS"<<std::endl;
}
int main(){
    for(L k:{10,9,8,6,5}){
        for(L t=0;t<MOD;t++){
            sig[t]=k%2?t:1;
            for(L i=k-1;i>0;i-=2)sig[t]=sig[t]*((t*t-i*i+MOD)%MOD)%MOD;
        }
        std::set<std::pair<L,L>> pairs{{1,1}};
        for(L p:{2,3,5,7}){
            L bound=1;
            for(L power=p;power<=k;power*=p)if(k%power)bound*=p;
            auto olds=pairs;
            for(auto [a,b]:olds)for(L j=p;j<=bound;j*=p){
                pairs.emplace(a*j,b);pairs.emplace(a,b*j);
            }
        }
        for(auto [a,b]:pairs)if(b>a)search(k,a,b);
    }
}
