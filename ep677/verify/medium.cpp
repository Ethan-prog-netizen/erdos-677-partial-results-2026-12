// Length seven: X=n+4, Y=m+4. Exhaust boxes q <= X < q_next.
#include <gmpxx.h>
#include <cassert>
#include <iostream>
#include <algorithm>
#include <vector>
#include <numeric>
using namespace std;
using Z=mpz_class;
using I=long;
constexpr I N=65536, f=2*N+32, mod=1000003;
static_assert(sizeof(I)==8);
I R[mod];
I residue(const Z& z){return mpz_fdiv_ui(z.get_mpz_t(),mod);}
Z F(Z x){Z v=x*x;return x*(v-1)*(v-4)*(v-9);}
void check(I a,I b){
    Z S=Z(1)<<f;
    Z z=(Z(b)<<(7*f))/a;
    mpz_root(z.get_mpz_t(),z.get_mpz_t(),7);
    Z A=z,B=S;
    Z p=1,q=0,p0=0,q0=1;
    Z limit=Z(1)<<N, lower=Z(1)<<42;
    I steps=0,tests=0,hits=0,peak=0;
    while(q<limit){
        assert(B>0);
        Z h,rem;
        mpz_fdiv_qr(h.get_mpz_t(),rem.get_mpz_t(),A.get_mpz_t(),B.get_mpz_t());
        A.swap(B);B.swap(rem);
        assert(h>=1 && h<(Z(1)<<40));I t=h.get_si();
        Z q1=q*t+q0,p1=p*t+p0;
        if(q>0 && q1>lower){
            I P=residue(p),Q=residue(q),P0=residue(p0),Q0=residue(q0);
            ++steps;peak=max(peak,t);
            for(I w=-6;w<=6;++w){
                I x=(12*mod+w*Q0-6*Q)%mod,y=(12*mod+w*P0-6*P)%mod;
                for(I v=-6;v<=t+7;v++){
                    ++tests;
                    if((v||w) && (a*R[y]-b*R[x])%mod==0){
                        Z X=v*q+w*q0;
                        if(X>=lower && X<limit && q<=X && X<q1){
                            Z Y=v*p+w*p0;
                            if(Y>=X+7){
                                ++hits;
                                assert(a*F(Y)!=b*F(X));
                            }
                        }
                    }
                    x+=Q;if(x>=mod)x-=mod;
                    y+=P;if(y>=mod)y-=mod;
                }
            }
        }
        q0.swap(q);q.swap(q1);p0.swap(p);p.swap(p1);
    }
    assert(q>=limit);
    cout<<a<<" "<<b<<" "<<steps<<" "<<tests<<" "<<hits<<" "<<peak<<" PASS"<<endl;
}
int main(){
    for(I x=0;x<mod;++x){
        I y=x;for(I i=1;i<=3;++i)y=y*((x*x-i*i)%mod)%mod;
        R[x]=y;
    }
    int count=0;
    for(I b=2;b<=60;b++)if(60%b==0)
        for(I a=1;a<b;a++)if(60%a==0 && gcd(a,b)==1){check(a,b);++count;}
    assert(count==22);
}
