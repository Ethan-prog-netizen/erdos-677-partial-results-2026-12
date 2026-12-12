// Produce two independent small linear forms for theta=(a/b)^(1/7).
// Compile with -DQUINTIC for the same construction at length five.
// GMP's internal half-gcd is used ONLY to guess witnesses; its output is
// not trusted. All proof obligations are checked by integer inequalities.
#include <gmpxx.h>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <vector>
#include <iostream>
#include <string>
#include <algorithm>
using Z=mpz_class;
using N=unsigned long;
extern "C" {
  struct hmatrix {mp_size_t alloc,n;mp_ptr p[2][2];};
  void __gmpn_hgcd_matrix_init(hmatrix*,mp_size_t,mp_ptr);
  mp_size_t __gmpn_hgcd_itch(mp_size_t);
  mp_size_t __gmpn_hgcd(mp_ptr,mp_ptr,mp_size_t,hmatrix*,mp_ptr);
}
static N bits(const Z& z){return mpz_sizeinbase(z.get_mpz_t(),2);}
static void report(const char* stage){
    std::cerr<<stage<<":"<<double(clock())/CLOCKS_PER_SEC<<"s ";
}
static Z guess(N a,N b,N f){
    N k=128;
    Z t=(Z(a)<<(7*k))/b;
#ifdef QUINTIC
    t=(Z(a)<<(5*k))/b;
    mpz_root(t.get_mpz_t(),t.get_mpz_t(),5);
#else
    mpz_root(t.get_mpz_t(),t.get_mpz_t(),7);
#endif
    while(k<f) {
        N j=std::min(f,2*k-16);
        t<<=j-k;k=j;
        Z z=t;
#ifdef QUINTIC
        z=(z*z)>>k;
        z=(z*t)>>k;
        z=(z*z)>>k;
        t=(6*a*t-b*z)/(5*a);
#else
        for(int i=0;i<3;++i)z=(z*z)>>k;
        t=(8*a*t-b*z)/(7*a);
#endif
    }
    return t;
}
// Directed scaled powers: 1,2,3,6,7 in degree seven; 1,2,4,5 in degree five.
static Z pow7(const Z& x,N f,bool upper){
    Z y=x;
#ifdef QUINTIC
    for(int i=0;i<3;++i){
        if(i<2)y=(y*y)>>f;
        else y=(y*x)>>f;
        if(upper)++y;
    }
#else
    for(int i=0;i<4;++i){
        if(i%2==0)y=(y*y)>>f;
        else y=(y*x)>>f;
        if(upper)++y;
    }
#endif
    return y;
}
static void find_pair(const Z&t,N f,Z& p,Z& q,Z& r,Z& s) {
    static_assert(GMP_NUMB_BITS==64 && sizeof(mp_limb_t)==8);
    mp_size_t n=f/64+1;
    std::vector<mp_limb_t> u(n+2),v(n+2),space(4*((n+1)/2+2)),
                         work(__gmpn_hgcd_itch(n)+32);
    u[f/64]=mp_limb_t(1)<<(f%64);
    std::copy_n(mpz_limbs_read(t.get_mpz_t()),mpz_size(t.get_mpz_t()),v.data());
    hmatrix h;
    __gmpn_hgcd_matrix_init(&h,n,space.data());
    mp_size_t z=__gmpn_hgcd(u.data(),v.data(),n,&h,work.data());
    assert(z && h.n>0 && h.n<=h.alloc);
    Z* columns[2][2]={{&q,&s},{&p,&r}};
    for(int i=0;i<2;++i)for(int j=0;j<2;++j)
        mpz_import(columns[i][j]->get_mpz_t(),h.n,-1,sizeof(mp_limb_t),0,0,h.p[i][j]);
}
static void writeZ(FILE* file,const Z& z){
    size_t done=mpz_out_raw(file,z.get_mpz_t());
    assert(done);
}
int main(int argc,char**argv){
    assert(argc==5);
    N a=std::stoul(argv[1]),b=std::stoul(argv[2]),E=std::stoul(argv[3]),f=2*E;
    assert(a>=1 && a<b && b<=60 && E>=4096 && E<=200000000);
    Z t=guess(a,b,f);
    report("newton");
    assert(t>0 && bits(t)<=f);
    Z p,q,r,s;
    find_pair(t,f,p,q,r,s);
    report("hgcd");
    assert(q>0 && s>0 && p>0 && r>0);
    assert(abs(p*s-q*r)==1);
    assert(std::max(bits(q),bits(s))<=E+256);
    Z x=q*t-(p<<f),y=s*t-(r<<f);
    assert(std::max(bits(x),bits(y))<=E+256);
    assert(b*pow7(t-1024,f,true) < (Z(a)<<f));
    assert(b*pow7(t+1024,f,false) > (Z(a)<<f));
    report("integercheck");
    FILE* file=std::fopen(argv[4],"wb");
    assert(file!=nullptr);
    for(auto v:{&p,&q,&r,&s,&t})writeZ(file,*v);
    int status=std::fclose(file);assert(!status);
    std::cout<<a<<" "<<b<<" "<<E<<" "<<bits(q)<<" "<<bits(s)<<" "<<bits(x)<<" "<<bits(y)<<" PASS"<<std::endl;
    std::cerr<<"\n";
}
