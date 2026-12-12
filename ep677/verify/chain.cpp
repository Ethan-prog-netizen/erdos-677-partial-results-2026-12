// Factor a previously certified unimodular matrix into positive integer
// matrices, with a small relative increase in column sizes at each step.
// The private GMP interface only suggests a split; verify by multiplication.
#include <gmpxx.h>
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <vector>
#include <array>
#include <string>
using Z=mpz_class;
using I=long;
using namespace std;
extern "C" {
  struct hmatrix {mp_size_t alloc,n;mp_ptr p[2][2];};
  void __gmpn_hgcd_matrix_init(hmatrix*,mp_size_t,mp_ptr);
  mp_size_t __gmpn_hgcd_itch(mp_size_t);
  mp_size_t __gmpn_hgcd(mp_ptr,mp_ptr,mp_size_t,hmatrix*,mp_ptr);
}
struct Mat {Z a,b,c,d;};
vector<Mat> leaves;
I bits(const Z& z){return mpz_sizeinbase(z.get_mpz_t(),2);}
Z convert(const mp_limb_t* x,mp_size_t n){
    Z z;mpz_import(z.get_mpz_t(),n,-1,sizeof(mp_limb_t),0,0,x);
    return z;
}
bool positive(const Mat& A) {return A.a>0 && A.b>0 && A.c>0 && A.d>0;}
// Decompose input A as B*C and prove both columns agree. The resulting
// product has determinant +/-1, so each integer factor is unimodular.
void split(const Mat& A,Mat& B,Mat& C){
    static_assert(GMP_NUMB_BITS==64 && sizeof(mp_limb_t)==8);
    mp_size_t n=mpz_size(A.a.get_mpz_t());
    assert(n>10 && A.a>A.c && positive(A));
    {
        vector<mp_limb_t> u(n+2),v(n+2),space(4*((n+1)/2+2)),
                          work(__gmpn_hgcd_itch(n)+32);
        copy_n(mpz_limbs_read(A.a.get_mpz_t()),n,u.data());
        copy_n(mpz_limbs_read(A.c.get_mpz_t()),mpz_size(A.c.get_mpz_t()),v.data());
        hmatrix h;
        __gmpn_hgcd_matrix_init(&h,n,space.data());
        mp_size_t z=__gmpn_hgcd(u.data(),v.data(),n,&h,work.data());
        assert(z>0 && z<=n && h.n>0 && h.n<=h.alloc);
        B={convert(h.p[0][0],h.n),convert(h.p[0][1],h.n),
           convert(h.p[1][0],h.n),convert(h.p[1][1],h.n)};
        C.a=convert(u.data(),z);C.c=convert(v.data(),z);
    }
    C.b=B.d*A.b-B.b*A.d;
    C.d=B.a*A.d-B.c*A.b;
    if(C.a<C.c) {swap(B.a,B.b);swap(B.c,B.d);swap(C.a,C.c);swap(C.b,C.d);}
    assert(positive(B) && positive(C));
    assert(B.a*C.a+B.b*C.c==A.a && B.c*C.a+B.d*C.c==A.c);
    assert(B.a*C.b+B.b*C.d==A.b && B.c*C.b+B.d*C.d==A.d);
}
void expand(Mat A,int depth=-1){
    I size=bits(A.a);
    if(depth==0 || (depth<0 && size<=65536)){
        assert(positive(A));
        leaves.push_back(std::move(A));return;
    }
    Mat B,C;
    // hgcd accepts either ordering, but split() always receives the larger
    // component first. Permuting the input rows is undone on the left.
    bool flip=A.a<A.c;
    if(flip){swap(A.a,A.c);swap(A.b,A.d);}
    split(A,B,C);
    A={};
    if(flip){swap(B.a,B.c);swap(B.b,B.d);}
    expand(std::move(B),depth<0?-1:depth-1);
    expand(std::move(C),depth<0?(size>=1200000?2:4):depth-1);
}
void check(I lo,I hi,I g,I E){
    I L=0,U=0,next=lo;
    for(auto &M:leaves){
        auto w={bits(M.a),bits(M.b),bits(M.c),bits(M.d)};
        L+=*min_element(w.begin(),w.end())-1;
        U+=*max_element(w.begin(),w.end())+1;
        // g is 1000 times the exponent. b=floor(log_2 X).
        while(next<=hi && (1000-g)*(next+1)+1000<=1000*L &&
              1000*(U+7)<=(1000+g)*next &&
              (1000-g)*(next+1)+1000*(U+2)<=1000*(2*E-536)) ++next;
    }
    if(next<=hi)cerr<<"gap at "<<next<<" (target "<<hi<<")"<<endl;
    assert(next==hi+1);
}
int main(int argc,char**argv){
    assert(argc==5);
    int a=stoi(argv[1]),b=stoi(argv[2]);
    FILE* f=fopen(argv[3],"rb"); assert(f);
    Mat A;
    for(auto v:{&A.c,&A.a,&A.d,&A.b})assert(mpz_inp_raw(v->get_mpz_t(),f));
    fclose(f);
#ifdef QUINTIC
    const I E=16800000;
#else
    const I E=151000000;
#endif
    assert(positive(A) && bits(A.a)>=E-256);
    expand(std::move(A));
#ifdef QUINTIC
    check(65536,1999999,150,E);
    check(2000000,15000000,195,E);
#else
    check(65536,499999,60,E);
    check(500000,133000000,120,E);
#endif
    f=fopen(argv[4],"wb");assert(f);
    for(auto &M:leaves)for(auto v:{&M.a,&M.b,&M.c,&M.d})
        assert(mpz_out_raw(f,v->get_mpz_t()));
    assert(!fclose(f));
    cout<<a<<" "<<b<<" blocks "<<leaves.size()<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<" PASS"<<endl;
}
