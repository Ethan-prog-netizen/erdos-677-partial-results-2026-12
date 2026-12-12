// Disjoint block pairs for lengths 5,6,8,9,10, using doubled centres.
// Use convergent boxes of floor(2^f (b/a)^(1/k)) / 2^f.
#include <gmpxx.h>
#include <cassert>
#include <iostream>
#include <numeric>
#include <array>
using namespace std;
using Z=mpz_class;
using I=long;
static_assert(sizeof(I)==8);
constexpr I top=65537, f=2*top+36, mod=1000003;
I R[mod];
I residue(const Z& z){return mpz_fdiv_ui(z.get_mpz_t(),mod);}
Z F(const Z& x,I k){Z r=1;for(I i=1;i<=k;i++)r*=x+2*i-k-1;return r;}
void check(I k,I a,I b){
    Z S=Z(1)<<f, z=(Z(b)<<(k*f))/a;
    mpz_root(z.get_mpz_t(),z.get_mpz_t(),k);
    Z A=z,B=S;
    Z p=1,q=0,r=0,s=1;
    Z limit=Z(1)<<top, lower=Z(1)<<43;
    I steps=0,tests=0,hits=0,peak=0,det=1;
    while(q<limit){
        assert(B>0);
        Z h,rem;
        mpz_fdiv_qr(h.get_mpz_t(),rem.get_mpz_t(),A.get_mpz_t(),B.get_mpz_t());
        A.swap(B);B.swap(rem);
        assert(h>=1 && h<(Z(1)<<40));I t=h.get_si();
        Z q1=q*t+s,p1=p*t+r;
        if(q>0 && q1>lower){
            I P=residue(p),Q=residue(q),R0=residue(r),S0=residue(s);
            ++steps;peak=max(peak,t);
            // w=px-qy; x=vq+js, y=vp+jr, w=j det.
            for(I w=-3;w<=28;++w){
                I j=w*det;
                I x=(64*mod+j*S0-28*Q)%mod,y=(64*mod+j*R0-28*P)%mod;
                for(I v=-28;v<=t+29;++v){
                    ++tests;
                    if((v||j) && (a*R[y]-b*R[x])%mod==0){
                        Z X=v*q+j*s;
                        if(X>=lower && X<limit && q<=X && X<q1){
                            Z Y=v*p+j*r;
                            if(Y>=X+2*k){
                                ++hits;
                                assert(a*F(Y,k)!=b*F(X,k));
                            }
                        }
                    }
                    x+=Q;if(x>=mod)x-=mod;
                    y+=P;if(y>=mod)y-=mod;
                }
            }
        }
        s.swap(q);q.swap(q1);r.swap(p);p.swap(p1);det=-det;
    }
    assert(q>=limit);
    cout<<k<<" "<<a<<" "<<b<<" "<<steps<<" "<<tests<<" "<<hits<<" "<<peak<<" PASS"<<endl;
}
int main(){
    for(I k:{5,6,8,9,10}){
        for(I x=0;x<mod;++x){
            I y=1;for(I i=1;i<=k;++i)y=y*(x+2*i-k-1+mod)%mod;
            R[x]=y;
        }
        I m=1;for(I j=2;j<=k;j++)m=lcm(m,j);
        I d=m/k;assert(d<(1L<<k));
        for(I b=2;b<=d;b++)if(d%b==0)
            for(I a=1;a<b;a++)if(d%a==0 && gcd(a,b)==1)check(k,a,b);
    }
}
