// Independent prime scan: odd Eratosthenes sieve. Separate upper starts;
// only primes (not prime powers), with an anchor in the preceding block.
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <algorithm>
#include <numeric>
#include <bit>
using I=int64_t;
using namespace std;
constexpr I simple=2000000;
uint32_t spf[simple+1];
vector<I> primes;
void prepare(){
    for(I p=2;p<=simple;p++)if(!spf[p]){
        primes.push_back(p);
        for(I j=p;j<=simple;j+=p)if(!spf[j])spf[j]=p;
    }
}
// Largest prime divisor, without a prime-power sieve.
I largest(I t){
    I best=1;size_t i=0;
    while(t>simple){
        I p=primes.at(i++);
        if(p*p>t)return max(t,best);
        if(t%p==0){
            best=max(p,best);
            while(t%p==0)t/=p;
        }
    }
    while(t>1){I p=spf[t];best=max(best,p);t/=p;}
    return best;
}
I size4(I k){return k*k*k*k;}
I scans=0,starts=0,anchors=0,near=0,fallbacks=0;
I mult,top;
// For a last resort, test whether a prime in the upper, longer prefix
// could possibly occur downstairs. If this fails to eliminate, halt.
void test(I m,I n,I K,I G,const vector<I>& fact,I p){
    for(I k=K;k<=min(G,m-n);++k){
        if(m>mult*size4(k))continue;
        bool killed=false;
        for(I j=1;j<=k;j++){
            I q=fact.at(m+j-p);
            if((n+k)/q==n/q){killed=true;break;}
        }
        if(!killed){
            cerr<<"not certified at "<<k<<" "<<n<<" "<<m<<endl;abort();
        }
    }
}
void verify(I p,I r,I K){
    ++scans;
    vector<I> qs(r-p);
    for(I t=p+1;t<r;t++)qs[t-p]=largest(t);
    for(I m=p;m+K<r;m++){
        ++starts;
        I G=min(top,r-m-1);
        vector<I> q(qs.begin()+m+1-p,qs.begin()+m+K+1-p);
        sort(q.rbegin(),q.rend());
        I P=q[0];
        for(I v=P;v<=m;v+=P){
            ++anchors;
            I lo=max(I(1),v-G+1),hi=min(m,v+G-1);
            bool ok=true;
            for(I a:q)if(hi/a==(lo-1)/a){ok=false;break;}
            if(!ok)continue;
            ++near;
            for(I n=max(I(1),v-G);n<=min(v-1,m-K);n++){
                bool possible=true;
                for(I a:q)if((n+G)/a==n/a){possible=false;break;}
                if(possible){++fallbacks;test(m,n,K,G,qs,p);}
            }
        }
    }
}
constexpr I W=1<<14;
uint64_t mask[W];
int main(int argc,char**argv){
    assert(argc==4);prepare();
    mult=stol(argv[1]);top=stol(argv[2]);
    assert(top>=47 && top<=700 && mult>=1 && mult<=12);
    I bound=mult*size4(top);
    ofstream out(argv[3]);assert(out);
    vector<I> start;
    for(I p:primes)start.push_back(p*p);
    I prev=2,count=1,peak=0,first=0;
    for(I A=3;!first;A+=128*W){
        I B=A+128*W;
        assert(B<simple*simple);
        fill_n(mask,W,~uint64_t(0));
        for(size_t i=1;i<primes.size() && primes[i]*primes[i]<B;i++){
            I j=start[i],d=2*primes[i];
            assert(j>=A);
            for(;j<B;j+=d){
                I u=(j-A)>>1;
                mask[u>>6]&=~(uint64_t(1)<<(u&63));
            }
            start[i]=j;
        }
        for(I w=0;w<W && !first;w++){
            for(uint64_t b=mask[w];b;b&=b-1){
                I q=A+128*w+2*countr_zero(b);
                I g=q-prev;
                peak=max(peak,g);
                if(g>47 && prev<=mult*size4(g-1)){
                    I K=47,H=top;
                    while(K<H){
                        I mid=(K+H)/2;
                        if(mult*size4(mid)<prev)K=mid+1;
                        else H=mid;
                    }
                    assert(K<g && prev<=mult*size4(K));
                    out<<prev<<" "<<q<<" "<<K<<"\n";
                    verify(prev,q,K);
                }
                if(q>bound){first=q;break;}
                ++count;prev=q;
            }
        }
    }
    out.close();assert(out);
    cout<<"limit primes first_above maxgap gaps starts anchors survivors fallbacks\n";
    cout<<bound<<" "<<count<<" "<<first<<" "<<peak<<" "<<scans<<" "<<starts<<" "
        <<anchors<<" "<<near<<" "<<fallbacks<<endl;
}
