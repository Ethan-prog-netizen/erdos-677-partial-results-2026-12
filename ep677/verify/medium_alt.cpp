// Independent complementary search for k=7. Inverse slope; windows in Y
// of fixed logarithmic width; integer Newton step with post-checks.
#include <gmpxx.h>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <set>
using Z=mpz_class;
using L=long;
static_assert(sizeof(L)==8);
constexpr L MOD=262139;
constexpr int F=131150;
Z powz(const Z& x,int d){Z z;mpz_pow_ui(z.get_mpz_t(),x.get_mpz_t(),d);return z;}
Z product(const Z &x){
    Z s=1;
    for(int i=-3;i<=3;i++)s*=x+i;
    return s;
}
L sig[L(MOD)];
L res(const Z& z){return mpz_fdiv_ui(z.get_mpz_t(),MOD);}
void search(L a,L b){
    const Z F1=Z(1)<<F,R=Z(a)<<(7*F);
    Z z=F1;
    for(;;){
        Z t=(6*z+R/(b*powz(z,6)))/7;
        if(t>=z)break;
        z.swap(t);
    }
    assert(b*powz(z,7)<R && R<b*powz(z+1,7));
    Z u=z+1,v=F1;
    Z p(0),q(1),r(1),s(0);
    Z coeff=v/u,left=v%u,qp=q*coeff+s;
    L visits=0,hits=0,mx=0;
    Z D=Z(1)<<42;
    for(int j=42;j<=65536;j++,D*=2){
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
        for(L i=h-11;i<=2*h+13;i++){
            L a0=(i*x+22*MOD-11*x0)%MOD;
            L b0=(i*y+22*MOD-11*y0)%MOD;
            for(L w=-11;w<=11;w++){
                ++visits;
                if((i||w) && (b*sig[a0]-a*sig[b0])%MOD==0){
                    Z Y=i*q+w*s;
                    if(Y>=D && Y<2*D){
                        Z X=i*p+w*r;
                        if(X>=(Z(1)<<42) && X<(Z(1)<<65536) && Y>=X+7){
                            ++hits;
                            if(b*product(X)==a*product(Y))std::abort();
                        }
                    }
                }
                a0+=x0;if(a0>=MOD)a0-=MOD;
                b0+=y0;if(b0>=MOD)b0-=MOD;
            }
        }
    }
    std::cout<<a<<" "<<b<<" "<<visits<<" "<<hits<<" "<<mx<<" PASS"<<std::endl;
}
int main(){
    for(L t=0;t<MOD;t++){
        sig[t]=1;
        for(int i=-3;i<=3;i++)sig[t]=sig[t]*(t+i+MOD)%MOD;
    }
    std::set<std::pair<L,L>> pairs;
    for(int i=-2;i<=2;i++)for(int j=-1;j<=1;j++)for(int k=-1;k<=1;k++){
        L a=1,b=1;
        for(auto [prime,exp]:{std::pair(2,i),std::pair(3,j),std::pair(5,k)}){
            for(int u=0;u<std::abs(exp);u++)(exp<0?a:b)*=prime;
        }
        if(a<b)pairs.emplace(a,b);
    }
    assert(pairs.size()==22);
    for(auto [a,b]:pairs)search(a,b);
}
