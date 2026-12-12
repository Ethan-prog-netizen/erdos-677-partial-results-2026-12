// Scan a prime gap once, for many m and k simultaneously. A core entry of
// all the possible upper blocks transports its largest prime power to each
// lower block. Intersect the unions of intervals of possible lower starts.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <fstream>
#include <vector>
#include <primesieve.hpp>
#include <gmpxx.h>
using namespace std;
using Z=long;
static_assert(sizeof(Z)==8);
Z maxk=463,mult=1;
Z primes=0,gaps=0,groups=0,redo=0,single=0,exact=0,coverage=0;
Z biggest=0;
vector<Z> base,large;
Z fourth(Z k){return k*k*k*k;}
mpz_class L(Z n,Z k){
    mpz_class z=1;
    for(Z i=1;i<=k;i++)mpz_lcm_ui(z.get_mpz_t(),z.get_mpz_t(),n+i);
    return z;
}
void cover(Z p,Z end,Z l,Z h,Z K){
    Z G=min(maxk,end-1-l);
    vector<Z> use;
    for(Z t=h+1;t<=l+K;t++)if(large[t-p]>G)use.push_back(large[t-p]);
    sort(use.rbegin(),use.rend());
    vector<pair<Z,Z>> possible,next;
    if(h>K)possible.push_back({1,h-K});
    for(Z q:use){
        next.clear();
        for(auto [x,y]:possible){
            for(Z t=x/q+1;t<=min(y+G,h)/q;t++){
                Z v=t*q;
                Z a=max(x,v-G),b=min(y,v-1);
                if(a<=b)next.emplace_back(a,b);
            }
        }
        possible.swap(next);
        if(possible.empty())break;
    }
    if(possible.size() && h>l){
        ++redo;Z mid=(l+h)/2;
        cover(p,end,l,mid,K);cover(p,end,mid+1,h,K);return;
    }
    groups++;coverage+=h-l+1;
    if(possible.size()){
        ++single;
        for(Z k=K;k<=G;k++)if(h<=mult*fourth(k)){
            mpz_class high=L(h,k);
            for(auto [a,b]:possible)for(Z n=a;n<=min(b,h-k);n++){
                exact++;
                if(high==L(n,k)){
                    cerr<<"FOUND "<<k<<" "<<n<<" "<<h<<endl;
                    abort();
                }
            }
        }
    }
}
void process(Z p,Z end,Z K){
    Z g=end-p;
    assert(g<4096 && K<g && end<4000000000000L);
    vector<Z> rem(g);large.assign(g,1);
    for(Z t=1;t<g;t++)rem[t]=p+t;
    for(Z a:base){
        if(a*a>=end)break;
        for(Z t=a-p%a;t<g;t+=a){
            Z b=1;
            while(rem[t]%a==0){rem[t]/=a;b*=a;}
            large[t]=max(large[t],b);
        }
    }
    for(Z t=1;t<g;t++)large[t]=max(large[t],rem[t]);
    for(Z l=p;l<end-K;){
        Z h=min(l+K/4,end-K-1);
        cover(p,end,l,h,K);l=h+1;
    }
}
int main(int argc,char**argv){
    assert(argc==4);mult=stol(argv[1]);maxk=stol(argv[2]);
    assert(mult>=1 && maxk>=47 && maxk<=700 && mult<=12);
    Z limit=mult*fourth(maxk);
    ofstream file(argv[3]);assert(file);
    primesieve::generate_primes(2000000,&base);
    primesieve::iterator it(1,limit+4096);
    Z K=47,p=it.next_prime();
    while(p<=limit){
        Z end=it.next_prime();
        ++primes;biggest=max(biggest,end-p);
        if(p>mult*fourth(K)){++K;assert(p<=mult*fourth(K));}
        if(end-p>K){
            ++gaps;file<<p<<" "<<end<<" "<<K<<"\n";
            process(p,end,K);
        }
        p=end;
    }
    file.close();assert(file);
    cout<<"limit primes first_above maxgap gaps starts groups splits spill exact\n";
    cout<<limit<<" "<<primes<<" "<<p<<" "<<biggest<<" "<<gaps<<" "<<coverage
        <<" "<<groups<<" "<<redo<<" "<<single<<" "<<exact<<endl;
}
