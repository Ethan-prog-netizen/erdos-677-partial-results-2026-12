"""Exact finite tests and an outward-rounded constant audit (no binary floats)."""
from math import factorial, gcd, lcm, prod, comb
from fractions import Fraction as Q
from pathlib import Path
from csv import reader
from collections import Counter
from itertools import product,combinations
import sys
from mpmath import iv
import sympy as sp
from flint import fmpz

if not __debug__:
    raise RuntimeError("Do not disable assertions")
iv.dps=100
I=iv.mpf
log,exp,sqrt=iv.ln,iv.exp,iv.sqrt
BASE=Path(__file__).resolve().parent
def show(label,x):
    print(label,iv.nstr(x,18))

def reductions():
    # Direct integer lcms, factorisation by prime powers and by excess factors.
    for k in [1,2,3,4,5,6,7,25]:
        M=lcm(*range(1,k+1))
        defects=set()
        for n in range(1,801):
            a=list(range(n+1,n+k+1))
            L=lcm(*a)
            D=prod(a)//L
            assert factorial(k-1)%D==0
            defects.add(D)
            U=[x//gcd(M,x) for x in a]
            assert L==M*prod(U)
            assert all(gcd(v,w)==1 for i,v in enumerate(U) for w in U[:i])
            R=1
            for p in sp.primerange(2,k+1):
                q=p
                while q<=k:
                    c=(n+k)//q-n//q
                    R*=p**(c-1)
                    q*=p
            assert D==R
        assert all(M% (k*(x//gcd(x,y)))==0 for x in defects for y in defects)
        print("reduction",k,"distinct sample defects",len(defects))
    x,y,z=sp.symbols('x y z')
    for k in [5,6,7,25]:
        assert sum(j*j for j in range(k-1,0,-2))==k*(k*k-1)//6
        assert sp.expand(prod(2*(x+i) for i in range(1,k+1))
            -(2*x+k+1)**(k%2)*prod((2*x+k+1)**2-j*j for j in range(k-1,0,-2)))==0
    assert sp.expand(prod(x+i for i in range(-3,4)))==x**7-14*x**5+49*x**3-36*x
    G=sp.expand((z+4)*(z+3)**2*z**2*(z-5)**2)
    assert G==z**7-42*z**5-44*z**4+465*z**3+900*z**2
    assert sp.expand(G.subs(z,x*x-4)-prod(x+i for i in range(-3,4))**2)==0
    # q>k occupancy and a matched-sign test, including overlap controls.
    for k in [5,6,7,25]:
        for q in range(k+1,3*k+2):
            for n in range(q):
                occupied=any((n+i)%q==0 for i in range(1,k+1))
                assert occupied==(iv.cos(iv.pi*(2*n+k+1)/q)>iv.cos(iv.pi*k/q))
    print("centered identities and sign tests PASS")

def rough():
    # Independent prototype: expand the stopped sieve for rational test cuts.
    # Direct primality of divisors is not used in the recursive expansion.
    for k in [5,6,7,25,43800]:
        for z,U in [(7,3),(17,4),(61,7),(127,11)]:
            samples=range(2*k,2*k+101)
            ps=list(sp.primerange(2,z+1))
            for n in samples:
                def crossing(u,d):
                    if d>=U:
                        assert d<=z and (sp.isprime(d) or d<U*U)
                        return int(not any(n%p==0 for p in ps[:u]))
                    if u==0:return 1
                    return crossing(u-1,d)-(crossing(u-1,d*ps[u-1]) if n%ps[u-1]==0 else 0)
                assert crossing(len(ps),1)==int(min(sp.factorint(n))>z)
    print("stopped sieve tests PASS")

def support():
    with (BASE/'gaps.csv').open() as f:
        rows=reader(f);next(rows);gaps=[tuple(map(int,row)) for row in rows]
    assert len(gaps)==63 and gaps==sorted(gaps)
    assert gaps[0]==(52,19609) and gaps[-1]==(1476,1425172824437699411)
    for g,p in gaps:
        assert fmpz(p).is_prime() and sp.nextprime(p)==p+g
    last=3999999999999999887
    assert last<4*10**18 and fmpz(last).is_prime()
    # These tests check the recorded jumps, NOT the published exhaustiveness.
    print("record endpoints, jumps and terminal prime PASS (exhaustiveness external)")
    # The regimes using the external gap table are checked at EVERY jump
    # of the cap, not just at the last k in the claimed range.
    assert 513<5**4 and 46**17<2**(41*4)
    assert Q(1926839,565178)<Q(341,100)
    assert last>5*10*3000000*(3000000//1476)**2
    assert last>20*3000000
    assert log(I(last)/5)>41 and log(I(3000000))<15 and log(I(4))<I('1.4')
    for h in range(2,5):
        assert 41*(1-Q(1,h)-Q(1,2952))>15+Q(7,5)*(h+1)
    bands=[(514,55711,17,4),(514,139250,4,1),(514,2533310,341,100),
           (514,2693512,17,5),(652,25540,9,2),(778,12774,19,4),
           (906,1111,5,1),(1132,6931,5,1),(1220,2410,11,2),(1476,1611,29,5)]
    for lo,hi,a,b in bands:
        t=lo
        while t<=hi:
            if t<1476:
                g,p=next((g,p) for g,p in gaps if g>t)
                end=min(g-1,hi)
            else:
                p=(t//1476)*last
                end=min((t//1476+1)*1476-1,hi)
            assert end**a<p**b
            t=end+1
        print("gap band",lo,hi,a,b,"PASS")
    for t,a,b in [(55712,17,4),(139251,4,1),(2533311,341,100),(2693513,17,5)]:
        assert t**a>=(t//1476*last)**b
    for k in range(47,336):
        for h in [2,3,4]:
            w=k-(k+h-1)//h
            assert k**(17*w) > ((h+1)**w*factorial(k-1)*lcm(*range(1,(h+1)*k+1)))**5
    for h in [2,3,4]:
        t=I(336)
        margin=(1-I(1)/h-1/t)*(I('3.4')*log(t)-log(5))-log(t)+1-1/t-(h+1)*log(4)
        assert margin>0
        assert I('3.4')*(1-I(1)/h-1/t)>1
        show("gap line margin "+str(h),margin)
    assert exp(I('7.266')*log(46))*2+47 < 2**43
    assert 4+4*sqrt(6)/3<I('7.266')
    assert Q(1926839,565178)>Q(17,5)
    for k in range(5,47):
        assert lcm(*range(1,k+1))//k < 3**k
    # Bounds used by the two searches, deliberately padded for k<=48.
    assert Q(48**2,12)*3/(1-Q(48,4096)**2)<580
    assert Q(2*48**2,6)*580/4096**2<Q(1,20)
    assert Q(48**2,4096**2)*580<Q(1,10)
    assert Q(48**2,6*2**19)<Q(1,1000)
    assert Q(2**86,2**96)<Q(1,1000)
    print("integer-slope and search margins PASS")

def analytic():
    rho=I(5)/16
    eps=I('0.00000001')
    delta=I(1)/2000
    H=2000000
    L=I(22000)
    # Low-start seam. Rounding up to an integral 90th power then taking
    # the next one costs less than 181 m^(89/90) for m >= exp(L).
    gamma=I('.01095')
    eta=I('.0053')
    assert 180*(1+2*exp(-L/90))**89<181
    assert exp((1-I(89)/90*(1+gamma))*L)>181
    assert exp((gamma/2-eta)*L)>4*exp(1)*(1+exp(-eta*L))
    assert exp((gamma-eta)*L)>10*H
    assert exp(gamma*L)>20
    assert 2*exp((I('.1')-I('.6875'))*L)<I('.5')
    assert sqrt(18+3*288)<30
    low=50*L**3*sqrt(L)*exp(-eta*L/2)
    assert low<I('1e-7')
    show("small-frequency bound / (k/L)",low)
    assert exp(L/50)>3594641
    assert I('0.2')/(L/50)**2 < I('0.000002')
    assert I('0.2')/(rho*L)**2 < eps
    assert exp(I('1.01')) < I('2.8')
    assert eps+L*exp(-L/2) < I('0.01')
    assert exp(L/1000)>6*H
    assert exp(L/1000)>4
    assert exp(L/5)-1>exp(L/10)
    assert I(1)/4-1/I('4.004') < delta
    assert 1+eps*I('4.002')/I('.002') < I('1.0001')
    assert (1-eps*I('4.002')/I('.002'))/(1+log(I('2.002'))/L)>I('.999')
    assert (1+log(I('2.002'))/L)/2<I('.5001')
    assert (1+log(I('2.002'))/L)/3<I('.3334')
    assert (1-rho+log(I('2.002'))/L)/2<I('.3438')
    def recip(v,w,e):
        return (1+e)*log(w/v)+2*e/(v*L)
    semis=(1+eps)*log(I('.5001')*(1-rho)/(I('.4999')*rho))+2*eps/(rho*(1-rho)*L)
    triples=recip(rho,I('.3334'),eps)*recip(rho,I('.3438'),eps)/(1-I('.3334')-I('.3438'))
    assert I('1.0001')*semis<I('.790')
    assert I('1.0001')*triples<I('.020')
    assert recip(I('.02'),rho,I('.000002'))+exp(-L/50) < 3
    show("semiprimes / window unit upper",I('1.0001')*semis)
    show("triples / window unit upper",I('1.0001')*triples)
    A=2*(2/iv.pi*(1+log(1000)/2)+1/(iv.pi**2*delta*1000))
    assert A<7
    tail=2/(iv.pi**2*delta*H)
    E_tail=8/(iv.pi**2*delta*H)
    assert 1+sum(I(1)/(2*j+1)**2 for j in range(1,4))+I(1)/14 < I('1.25')
    res=8*I('1.25')/(15*iv.pi**2)
    assert res < I('.068')
    loss=32*delta+res+2*tail+tail**2+2*E_tail
    assert loss<I('.087')
    show("resonance plus boundary and tail",loss)
    margin=((1-I('.087'))*I('.999')-(1+I('.087'))*I('.82'))*I('.002')-65*I('1e-7')
    assert margin>0
    show("contradiction margin in units k/log k",margin)
    assert 40*3*sqrt(6)<512
    assert 3*sqrt(3)*sqrt(3)<16
    assert sqrt(54+12*512)<100
    assert 6*sqrt(3*512)<240 and 8*sqrt(2)+6<20
    assert log(2)+I('.05')<I('.75')
    assert I('.11')/256*4000>I('1.71')
    for r in [6,7,8,9,10,16,32,128]:
        Lr=I({6:22000,7:44000}.get(r,(80000+4000*(r-8))*2**max(r-8,0)))
        c=I('.2') if r<8 else I('.22')
        B={6:I(6),7:I('6.68')}.get(r,I('1.79')+I(11)*r/16)
        t=c/2**r
        assert (r+2)*(1-rho)+rho-4*c > B-1+I('.009')
        assert (r+1)*I('.96')-4*c>B-1+I('.001')
        assert (r+1)*(1-rho)-4*c>1
        assert I('.02')>2*t and I('.079')>4*t
        assert 2*c<1-rho
        y=t*Lr/2
        assert y>I('34.374')
        assert 512*Lr**2*exp(-4*y)+100*Lr**3*exp(-2*y)+20*Lr**2*exp(-I('.004')*Lr)+240*Lr*exp(-y)<I('1e-7')
    y=I('34.375')
    uniform=512*80000**2*exp(-4*y)+100*80000**3*exp(-2*y)+20*22000**2*exp(-88)+240*80000*exp(-y)
    assert uniform<I('1e-7')
    show("uniform rough error / (k/L)",uniform)
    for floor in ['10.69','123.88','696.7273','696.73']:
        ell=I(floor)
        test=240*ell*exp(-I('.11')*ell/256)
        assert test>I('1e-7')
        show("out of range diagnostic at L="+floor+", last term alone",test)
    show("log(43800)",log(43800))
    print("analytic margins PASS")

def rank_examples():
    # For small instances compute the actual rank over a finite field by
    # sparse elimination. These are stress tests, not the proof in characteristic 0.
    x,y=sp.symbols('x y')
    for k in [5,6,7,25]:
        f=sp.Poly(prod(y+i for i in range(k))-2*prod(x-i for i in range(k)),x,y)
        N=k+3;s=2
        piv={}
        units=0
        for i in range(N):
            for j in range(N):
                if i+j>2*N-s-k: continue
                units+=1
                v={(a+i)*N+b+j:int(w)%101 for (a,b),w in f.terms()
                   if a+i<N and b+j<N and int(w)%101}
                while v:
                    h=min(v)
                    if h not in piv:
                        a=pow(v[h],-1,101);piv[h]={l:(a*c)%101 for l,c in v.items()}
                        break
                    a=v[h]
                    for l,c in piv[h].items():
                        v[l]=(v.get(l,0)-a*c)%101
                        if v[l]==0:del v[l]
        assert units==N*N-comb(k+s-1,2)
        assert len(piv)<=N*N-N-comb(s-1,2)
        cut=comb(N,2)
        assert units-cut-(cut-comb(s-1,2))==N-k*s-k*(k-3)//2
        print("rank stress",k,N,units,len(piv),"reduced",units-cut,len(piv)-cut)
    # An independent small sparse multiplication check for the second
    # auxiliary construction, using an actual polynomial null vector.
    for k in [5,6,7]:
        f=sp.Poly(prod(y+i for i in range(k))-2*prod(x-i for i in range(k)),x,y)
        N=2*k+3
        D=k+1
        rows=[(i,j) for i in range(N) for j in range(N-i)]
        rmap={m:i for i,m in enumerate(rows)}
        cols=[(i,j) for j in range(k) for i in range(D+1-j)]
        t=[(i,j) for (i,j) in rows if i+j<=N-2]
        A=sp.zeros(len(rows),len(cols)+len(t))
        for c,m in enumerate(cols): A[rmap[m],c]=1
        for j,(a,b) in enumerate(t):
            for (r,s),v in f.terms():
                if a+b+r+s<N:
                    A[rmap[(a+r,b+s)],len(cols)+j]=-v
        Y=A.nullspace()
        assert len(Y)>=len(cols)+len(t)-len(rows)>0
        assert all(any(v[:len(cols)]) for v in Y)
        print("upper jet stress",k,N,len(rows),len(cols)+len(t),len(Y))

def large():
    for k in [5,6,7,25,336,43800]:
        N=k*(k-1);s=1
        d=N-k*s-k*(k-3)//2
        assert d*2==N and comb(N,2)==d*(N-1)
        assert 4*factorial(k)**2+1<=k**(2*k) if k<=336 else k*k>=5
        assert 2*k*N+k*(2*k*N+4)+1<2*k**4
        assert 2*k**4>N*(3*k+1)+4
        assert 6*k**(4*k+2)*2<k**(6*k) if k<=336 else 12<k
    # Direct upper and lower construction; compare the slack using actual
    # monomial counts instead of the reduced formula.
    for k in [5,6,7,25,47,43800]:
        for multiplier in [2,3,10,101]:
            N=multiplier*k*k
            s=N//k-k;D=N//k+k
            sl=N*N-comb(k+s-1,2)-(N*N-N-comb(s-1,2))
            su=sum(D+1-j for j in range(k))+comb(N,2)-comb(N+1,2)
            assert sl==su==k*(k+3)//2
            assert 2*su*N>=k*k*(N+1)
            assert 1+2*k+Q(N,2)<=Q(N*N,10*k)
            assert 2*k*N+Q(21*N*N,10)+1<Q(5*N*N,2)
            assert N<=Q(N*N,10*k)
    assert sqrt(I('2.5'))*(I(10)/9+I(1)/25)<2
    bits=133000000
    for N,s,m,h,t,b,g in [(70,5,1,13,14,65536,Q(60,1000)),
                         (448,54,1,13,14,500000,Q(120,1000)),
                         (6000,853,1,13,14,bits,Q(1421,10000)),
                         (7453,2125,2,23,24,2**28,Q(2851,10000))]:
        d=m*N-comb(m,2)-7*s-14
        r=comb(N,2)-comb(s-1,2)
        assert N*N-comb(N-m+1,2)-comb(7+s-1,2)-r==d
        A=(t*r+d-1)//d
        C=A+(N*N).bit_length()+h
        D=h*N+7*C
        assert 2**t>=2**(h+1)
        assert d>0 and D+1<b and s*b-C-3*N>g*b*N
        print('grid parameters N s multiplicity slack boxbits normbits resultantbits',N,s,m,d,A,C,D)
    assert 61*100<2**13 and 61**2*1452<2**23
    assert 60<2**7 and 2*(2-Q(1,2))/(1-Q(9,2**84))<4
    assert 65536+60*6<2**17 and 7*2**4>64
    assert Q(40)*2<128
    assert Q(8579,10000)*176000001+290<151000000
    assert Q(11421,10000)*133000000>151000000+265
    assert 2*Q(7149,10000)*187730001 < 2**28-16000
    assert Q(2,1)/Q(7149,10000)>Q(27975,10000)
    assert 101**4<2**27 and 20820542277+2<2**35
    assert Q(40,2**128)+Q(1,2**16000)<Q(1,2**35)
    assert 43800**17<3999999999999999887**5
    print('large-point margins PASS')

def moment():
    # Count small moment fibres and check the nonsingular congruence bound
    # for unordered tuples. Reports concern only these test parameters.
    for h,p in [(2,5),(3,5)]:
        m=p**h
        def powers(t,modular):
            return tuple(sum(a**j for a in t)%(p**j if modular else m)
                         for j in range(1,h+1))
        def fibres(modular):
            return Counter(powers(t,modular) for t in combinations(range(m),h)
                           if len({x%p for x in t})==h)
        fs=fibres(True);full=fibres(False)
        assert max(full.values())==1 and max(fs.values())==p**(h*(h-1)//2)
        print('lift test h p fibres max',h,p,len(fs),max(fs.values()))
    for h in [2,3,4]:
        v=Counter(tuple(sum(a**j for a in t) for j in range(1,h+1))
                  for t in product(range(1,6),repeat=h))
        J=sum(c*c for c in v.values())
        assert J<=factorial(h)*5**h
        print('moment at s=h',h,J)
    for h in [19,20,25,100,129,10000]:
        assert I('.5')*exp(-8+1/I(h))<I('.001')
        assert 33*h*h+7*h+5+1<40*h*h
        assert h**100>3594641
        assert h+1<=2*h
    v=I(8000)
    assert 12*(1+log(2)+v)<exp(I('.03')*v)
    assert log(3)+I('1.6')*log(12)<I('.05')*1000*8
    assert I('1.6')*log(12)+log(3)/8<I('.05')*1000
    assert I('1.2')*(I('.25')-log(2)/1000)>I('.25')
    assert log(47)+2*log(8)<I('.6')*8000
    assert 501*Q(12,5)**3<7000
    assert Q(12,5)**2/4000+Q(7000,3000000)<Q(4,1000)
    assert Q(6,100)*Q(1,4)-Q(4,1000)>Q(1,100)
    assert 64*Q(12,5)**4<2200
    assert Q(11,16)/250000/Q(3,2)**2>Q(1,1000000)
    assert 10**9*64*log(16)<16**11
    assert 612*I(16)**(-467)<I('1e-7')
    assert 10**15/(10**9*log(10**15))>64
    for B in [8,10,25,100,1000,1000000]:
        L=10**9*I(B)**2*log(2*B)
        assert I(11)/16*L>=3000000*I('1.5')*B*log(I('4.5')*B)
        assert L<(2*B)**11
        assert I(3)/2*B>(B+I('.001'))/(I(11)/16)
    print('explicit moment and Taylor budgets PASS')

def height_ranges():
    # Outer boxes and their inverses.
    for k in [5,6,7,8,9,10]:
        D=lcm(*range(1,k+1))//k
        assert D<2**k
        B=Q(k*k-1,6)*Q(3,2)/(1-Q((k-1)**2,2**86))
        assert B<25 and (k!=7 or B/4<4)
        for p in sp.factorint(D):
            assert 2*sp.factorint(D)[p]<k
    assert Q(2**(2*65538),2**131150)<Q(1,2**70)
    assert 2**36*524287+100*524287<2**63
    assert 5*2**6>7*2**4 and 65536+60*6<2**17
    assert 2**17*64<7*2**21
    for k,h,params in [(5,8,[(100,16,65536,1500),(1000,196,2000000,1950)]),
                        (7,13,[(70,5,65536,600),(448,54,500000,1200),
                               (6000,853,133000000,1421)])]:
        bound=prod(1+j*j for j in range(1,k//2+1))
        assert (1+lcm(*range(1,k+1))//k)*bound<2**h
        for N,s,b,g in params:
            d=N-k*s-k*(k-3)//2
            r=comb(N,2)-comb(s-1,2)
            assert d>0 and N>=k+s
            A=((h+1)*r+d-1)//d
            C=A+(N*N).bit_length()+h
            assert h*N+k*C+1<b and 10000*(s*b-C-3*N)>g*b*N
            print('center grid k N s start slack Bbits Cbits resultantbits',k,N,s,b,d,A,C,h*N+k*C)
    for E,g,b,h in [(16800000,1950,15000000,20800000),
                     (151000000,1421,133000000,176000000)]:
        assert (10000+g)*b>10000*(E+265)
        assert (10000-g)*(h+1)<10000*(E-290)
    print('all central thresholds and terminal inequalities PASS')
    # Rational height and quadratic-form inequalities in the count argument.
    assert 4**20==2**40 and 320<2**16 and 4**2*3<100
    v,w,a,x=sp.symbols('v w a x')
    M=sp.Matrix([[w**2,-2*w,1,0],[-w**2,0,1,a*(w**2-1)],[0,0,0,1],[1,0,0,0]])
    assert sp.expand(M.det()**2-4*w**2)==0
    assert Q(8,5)*2+1==Q(21,5)
    assert Q(2,3)*Q(5,8)<Q(1,2)
    for k in (5,6,7,25,46,43800):
        assert 2**k>k**2 and 2**40*k**10>100*k**2
    print('count comparison, determinant and exponents PASS')

def reports(first,second):
    def readlog(path):
        entries={}
        with open(path) as f:
            for line in f:
                if line[:1].isdigit():
                    w=list(map(int,line.split()))
                    assert w[0] not in entries
                    entries[w[0]]=w
        return entries
    A=readlog(first);B=readlog(second)
    assert A.keys()==B.keys()==set(range(5,47))
    for k,u in A.items():
        v=B[k]
        assert len(u)==8 and len(v)==7
        assert (u[1],u[4],u[5])==(v[1],v[2],v[3])
        assert u[-1]==v[-1]==0
        assert u[1]==prod(2*e+1 for e in sp.factorint(lcm(*range(1,k+1))//k).values())//2
    for bottom in [5,25]:
        print('cross-checked',bottom,46,'strip column totals',*(sum(A[k][j] for k in range(bottom,47)) for j in range(1,8)))
        print('cross-checked',bottom,46,'rows column totals',*(sum(B[k][j] for k in range(bottom,47)) for j in range(1,7)))

if __name__=='__main__':
    if len(sys.argv)==3:
        reports(*sys.argv[1:])
    else:
        assert len(sys.argv)==1
        print('mpmath.iv.dps',iv.dps)
        reductions();rough();analytic();support();rank_examples();large();moment();height_ranges()
    print("PASS")
