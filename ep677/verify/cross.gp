\\ PARI/GP checks. GP reals here are a separate high-precision check,
\\ not interval arithmetic. audit.py carries the outward-rounded tests.
default(recover,0);
default(realprecision,120);
must(v,s)=if(!v,error(s));
{
  my(J=0);
  for(k=1,46,
    my(M=lcm(vector(k,t,t)), D=M/k, fac=factor(D));
    must(D<3^k,"scale ratio");
    if(k>=5,J+=(prod(j=1,matsize(fac)[1],1+2*fac[j,2])-1)/2);
    must(sum(j=1,k,(2*j-k-1)^2)==k*(k^2-1)/3,"sum of offsets");
    if(k==5||k==6||k==7||k==25,
      for(x=1,500,
        my(P=prod(i=1,k,x+i),L=lcm(vector(k,i,x+i)));
        must(L==M*prod(i=1,k,(x+i)/gcd(x+i,M)),"excess");
        must(((k-1)!)%(P/L)==0,"defect");
      )
    )
  );
  print("admissible ratio count (k 5..46) ",J);
  must(J==48957666,"total ratios");
}
{
  my(G=prod(j=-3,3,'x+j));
  must(G=='x^7-14*'x^5+49*'x^3-36*'x,"septic");
  my(H='y^7-42*'y^5-44*'y^4+465*'y^3+900*'y^2);
  must(subst(H,'y,'x^2-4)==G^2,"degree-seven quotient");
  my(A=Set(concat(vector(5,i,concat(vector(3,j,vector(3,t,2^(i-3)*3^(j-2)*5^(t-2))))))));
  A=vecsort(A);
  must(#A==45 && A[23]==1,"defect options");
  for(i=24,45,
    must(polisirreducible('x^7-A[i])&&polisirreducible('x^7-A[i]^2),"binomial");
  );
  print("septic ratios: ",A[24..45]);
}
{
  my(T=readstr("verify/gaps.csv"), prev=0);
  must(#T==64,"expected jumps");
  for(i=2,#T,
    my(v=strsplit(T[i],","),g=eval(v[1]),p=eval(v[2]));
    must(p>prev && isprime(p) && isprime(p+g),"record endpoint");
    for(j=1,g-1,must(!isprime(p+j),"intermediate prime"));
    prev=p;
  );
  must(isprime(3999999999999999887),"terminal prime");
  print("63 table jumps and terminal prime PASS; record completeness from paper");
  my(P=3999999999999999887,TAB=vector(63,i,vector(2,j,eval(strsplit(T[i+1],",")[j]))));
  must(10*3000000*2033^2<P/5 && log(P/5)>41 && log(3000000)<15 && log(4)<7/5,"scaled gaps");
  for(h=2,4,must((1-1/h-1/2952)*41>15+(1+h)*7/5,"slope"));
  must(1926839/565178<341/100 && 513<5^4,"rational exponents");
  my(bands=[[514,55711,17,4],[514,139250,4,1],[514,2533310,341,100],[514,2693512,17,5],[652,25540,9,2],[778,12774,19,4],[906,1111,5,1],[1132,6931,5,1],[1220,2410,11,2],[1476,1611,29,5]]);
  for(i=1,#bands,
    my(d=bands[i],z=d[1]-1);
    for(j=1,#TAB,
      my(x=min(TAB[j][1]-1,d[2]));
      if(x>z,must(TAB[j][2]^d[4]>x^d[3],"record interval");z=x)
    );
    for(j=1,d[2]\1476,
      my(x=min(1476*j+1475,d[2]));
      must((j*P)^d[4]>x^d[3],"dilation band");z=x
    );
    must(z==d[2],"omitted endpoint");
  );
  print("10 finite power bands PASS");
}
{
  my(M=vector(1676),v=1);
  for(i=1,#M,v=lcm(v,i);M[i]=v);
  for(k=47,335,
    for(h=2,4,
      my(w=k-((k+h-1)\h));
      must(k^(17*w)>((h+1)^w*prod(i=1,k-1,i)*M[(h+1)*k])^5,"line");
    )
  );
  for(h=2,4,
    must((1-1/h-1/336)*(17/5*log(336)-log(5))-log(336)+1-1/336>(h+1)*log(4),"line tail")
  );
  must(2*46^(4+4*sqrt(6)/3)+47<2^43,"finite endpoint");
  print("small slope cases and monotone endpoints PASS");
}
{
  my(rho=5/16, eps=1/10^8, D=1/500, L=22000, er=1/500000);
  my(g=219/20000,eta=53/10000);
  must(89*log(1+2*exp(-L/90))<log(181/180),"rounding at 90th powers");
  must(L*(1-89*(1+g)/90)>log(181),"prime interval");
  must((g/2-eta)*L>log(4)+1+log(1+exp(-eta*L)),"short shift");
  must((g-eta)*L>log(20000000),"independent frequencies");
  must(50^2*L^7*exp(-eta*L)<1/10^14,"first derivative budget");
  my(ss=log((5001/4999)*(1-rho)/rho)*(1+eps)+2*eps/(L*rho*(1-rho)));
  my(sss=(log((3334/10000)/rho)*(1+eps)+2*eps/(L*rho))*(log((3438/10000)/rho)*(1+eps)+2*eps/(L*rho))/(1-6772/10000));
  must((ss+sss)*10001/10000<82/100,"semiprime and triple budget");
  must((rho*L)^2*eps>1/5 && (L/50)^2*er>1/5 && exp(L/50)>3594641,"theta");
  must((1+er)*log(50*rho)+100*er/L+exp(-L/50)<3,"prime harmonic sum");
  must((1-(4+D)/D*eps)/(1+log(2+D)/L)>999/1000,"short-interval primes");
  my(delta=1/2000,T=2000000,t=2/(Pi^2*delta*T),R=10/(15*Pi^2));
  must(4/Pi*(1+log(1000)/2)+2/(Pi^2*delta*1000)<7,"l1");
  must(R+32*delta+10*t+t^2<87/1000,"Fourier");
  must(((1-87/1000)*999/1000-(1+87/1000)*82/100)*D>65/10^7,"witness");
  print("composite ratio upper ",precision((ss+sss)*10001/10000,18));
  print("total retained resonance and trimming bound ",precision(R+32*delta+10*t+t^2,18));
}
{
  for(r=6,64,
    my(c=if(r<8,1/5,11/50),B=if(r==6,6,if(r==7,167/25,179/100+11*r/16)));
    my(L=if(r==6,22000,if(r==7,44000,(80000+4000*(r-8))*2^(r-8))));
    my(t=c/2^r);
    must((r+2)*11/16+5/16-4*c>B-1+9/1000,"prime short shift");
    must((r+1)*24/25-4*c>B-1+1/1000,"mask");
    \\ L^2 exp(-L/250) decreases for L >= 22000, so avoid exponent overflow.
    must(512*L^2*exp(-2*t*L)+100*L^3*exp(-t*L)+20*22000^2*exp(-88)+240*L*exp(-t*L/2)<1/10^7,"rough error");
  );
  my(L=80000,d=275/8);
  must(512*L^2*exp(-4*d)+100*L^3*exp(-2*d)+20*22000^2*exp(-88)+240*L*exp(-d)<1/10^7,"uniform error");
  must(log(2)+1/20<3/4 && 4000*11/(100*256)>171/100,"monotone envelope");
  for(i=1,4,my(L=[1069/100,12388/100,6967273/10000,69673/100][i]);must(240*L*exp(-11*L/25600)>1/10^7,"diagnostic floor"));
  print("reciprocal and scale inequalities PASS");
}
{
  for(k=5,150,
    my(n=k*(k-1),d=n-k-k*(k-3)/2);
    must(d==n/2 && (n-1)*d==binomial(n,2),"smallest threshold");
    must(4*(k!)^2+1<k^(2*k) && 1+2*k*n+k*(2*k*n+4)<2*k^4,"coefficient cost");
    must(2*k^4>(3*k+1)*n+4,"positive extraction");
    for(j=2,12,
      my(N=j*k^2,s=j*k-k,D=j*k+k);
      must(N-binomial(k+s-1,2)+binomial(s-1,2)==k*(k+3)/2,"lower slack");
      must((D+1)*k-binomial(k,2)-N==k*(k+3)/2,"upper slack");
      must(k^2*(N+1)<=k*(k+3)*N,"height");
      must(2*k*N+21*N^2/10+1<5*N^2/2 && 1+2*k+N/2<=N^2/(10*k),"grid sizes");
    )
  );
  print("two-sided rank counts PASS");
  for(t=1,4,
    my(n=[70,448,6000,7453][t],s=[5,54,853,2125][t],L=[65536,500000,133000000,2^28][t],c=[3/50,3/25,1421/10000,2851/10000][t]);
    my(f=if(t==4,2,1),h=if(f==2,23,13),m=sum(i=0,n-1,max(0,min(n-1,2*n-7-s-i)-max(0,n-f-i)+1)));
    my(r=sum(i=0,n-1,max(0,min(n-1,2*n-s-i)-(n-i)+1)));
    my(box=ceil((h+1)*r/(m-r)),norm=box+h+logint(n^2,2)+1);
    must(7*norm+h*n+1<L,"resultant");must(n*c*L+norm+3*n<s*L,"extraction");
    print("N=",n," slack=",m-r," boxbits=",box," normbits=",norm);
  );
  must(8579*176000001<10000*(151000000-290),"determinant high");
  must(43800^(17/5)<3999999999999999887 && 60^(1/7)<2,"small parameters");
  must(11421*133000000>10000*(151000000+265),"determinant low");
  must(2*7149*187730001<10000*(2^28-16000),"conditional endpoint");
  must(2*10000/7149>27975/10000 && 61^2*1452<2^23 && 6100<2^13,"septic powers");
}
{
  for(h=2,4,
    my(Q=Map(),n=0);
    forvec(v=vector(h,i,[1,5]),
      my(key=vector(h,j,sum(i=1,h,v[i]^j)),x=0);
      if(!mapisdefined(Q,key,&x),x=0);
      mapput(Q,key,x+1);n+=2*x+1;
    );
    must(n<=h!*5^h,"Newton fibres");print("J(h,h,5) ",h," ",n)
  );
  for(h=2,3,
    my(q=5^h,Q=Map(),peak=0);
    forvec(v=vector(h,i,[0,q-1]),
      if(#Set(v%5)==h,
        my(key=vector(h,j,sum(i=1,h,v[i]^j)%5^j),x=0);
        if(!mapisdefined(Q,key,&x),x=0);
        mapput(Q,key,x+1);peak=max(peak,x+1);
      ),2);
    must(peak==5^binomial(h,2),"congruence count");print("lift ",h," ",#Q," ",peak)
  );
  must(exp(1/19-8)<1/500 && 420<=500,"mean value error");
  must((1+8000+log(2))*12<exp(240),"geometric sums");
  must(501*(12/5)^3<7000 && (12/5)^2/4000+7/3000<1/250,"constants");
  must(64*(12/5)^4<2200 && (3/2)^2*250000<11*10^6/16,"moment saving");
  must(612*16^(-467)<10^-7 && 10^9*64*log(16)<16^11,"tail");
  must(10^15>8^2*10^9*log(10^15),"growing exponent");
  for(k=5,10,
    my(d=lcm(vector(k,j,j))/k,c=(k^2-1)/4*2^86/(2^86-(k-1)^2));
    must(d<2^k && c<25 && (k!=7 || c<16),"continued fraction windows")
  );
  must(65536+360<2^17 && 2^17*64/7<2^21,"powering errors");
  for(i=1,2,
    my(N=[100,1000][i],s=[16,196][i],E=[65536,2000000][i],g=[3/20,39/200][i]);
    my(m=sum(j=0,N-1,max(0,min(N-1,2*N-5-s-j)-max(0,N-1-j)+1)));
    my(r=sum(j=0,N-1,max(0,min(N-1,2*N-s-j)-(N-j)+1)));
    my(box=ceil(9*r/(m-r)),C=box+9+logint(N^2,2));
    must(m>r && 8*N+5*C+1<E && (s-N*g)*E>C+3*N,"quintic gap");
    print("quintic N=",N," slack=",m-r," boxbits=",box," normbits=",C);
  );
  must(161*20800001<200*(16800000-290) && 239*15000000>200*(16800000+265),"quintic end");
  must(13*2*5<2^8 && 4^20==2^40 && 2^16>320,"quadratic forms");
  must(abs(polcoef(matdet(['x^2,-2*'x,1,0;-'x^2,0,1,'y*('x^2-1);0,0,0,1;1,0,0,0]),1,'x))==2,"independence");
  print("PASS");
}
quit(0);
