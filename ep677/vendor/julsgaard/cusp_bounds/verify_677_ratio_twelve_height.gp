\\ Load after the rank, collision class and ratio-twelve local verifiers.
\\ The Kummer quartics specialize Flynn's tables to the ratio-twelve sextic.
\\ https://people.maths.ox.ac.uk/flynn/genus2/kummer/
default(recover, 0); \\ A failed check stops gp with exit status 1.

read("verify_677_genus2_reduction.gp");
read("verify_677_genus2_height.gp");

ratio_twelve_height_forms() = {
    my(coefficients=[
        [0, 0, 0, -36, 36864, 0, 0, -384, 21600, 1, 0, 0, 0, -6912, -46656, 0, -4, 0, 230400, 0, 1200, 6912, 0, -54144, -995328, 0, 0, 387072, -384, 995328, 0, -5184, 230400, 3110400, 36864],
        [0, 0, -108, 294912, -8294400, 0, -768, 129600, -88971264, 0, 0, -7693056, -13824, -7520256, 191102976, 4, 0, 460800, -27869184, 0, -41472, -92454912, -707328, -739528704, 223948800, 0, -294912, 739528704, -7962624, 88473600, 1198374912, -460800, 2383478784, 20791296, 1624375296],
        [0, 0, 768, -21600, -21869568, 4, 0, -230400, -4292352, -3000, 13824, 99975168, 147456, 386353152, 27993600, 0, 4800, -27648, -301473792, 0, -3570048, 1549559808, 1990656, 568857600, 599851008, 768, -3981312, -630374400, -230400, 2996600832, 99975168, -3110400, -301473792, -618098688, 5137661952],
        [0, 4, 0, -460800, 11280384, 0, 0, -55296, 20791296, 0, -707328, 581603328, -1990656, 223948800, 1327104, 0, 0, -294912, -747823104, -768, -5971968, 88473600, 0, 3577872384, -7520256, -15552, 460800, -3577872384, 18662400, -92454912, -1107800064, 294912, -4013162496, -10408034304, -1194393600],
        [1, 0, 230400, -25920000, 8982503424, 0, 13824, -84934656, -68182953984, 93312, -772706304, 40789868544, -111974400, 229968543744, 3535736832, 0, 186624, -398794752, -4416602112, 1990656, -648345600, 236609372160, -1199702016, 224020463616, 94468571136, 230400, -2391441408, -42170056704, -84934656, 1050747863040, 1031419920384, -3732480000, 1976843501568, 748375179264, 3104701415424]
    ]);
    my(monomials=apply(kummer_monomial,kummer_exponents(4))~);
    apply(row->row*monomials,coefficients);
};

ratio_twelve_check_pairing(f,forms,g,r,l,G) = {
    my(change=[0,0,0,1,0,0;1,-1,0,3,-2,1;-1,1,0,-3,1,0;
        1,-1,0,3,-1,1;-4,3,1,-10,6,-2;0,1,0,-2,0,-1]);
    require(abs(matdet(change))==1 && vecmax(apply(vecsum,Vec(abs(change~))))==26,
        "unexpected basis change or coefficient bound");
    my(basis=vector(6,i,
        my(D=[1,0]);
        for(j=1,6,my(c=change[j,i],T=jac_mul(g,G[j],abs(c)));D=jac_add(g,D,if(c<0,jac_neg(T),T)));
        D;
    ));
    my(diag=apply(D->kummer_divisor_height_interval(f,forms,g,r,l,D,7,74,15),basis));
    my(upper=[1,3/2,5/2,2,7/2,9/2]);
    require(vecmin(vector(6,i,upper[i]-diag[i][2]))>0 && vecprod(upper)<16^2,
        "unexpected upper bounds on the reduced basis");
    my(lo=matrix(6,6),hi=matrix(6,6));
    for(i=1,6,
        [lo[i,i],hi[i,i]]=diag[i];
        for(j=i+1,6,
            my(interval=kummer_divisor_height_interval(f,forms,g,r,l,jac_add(g,basis[i],basis[j]),7,74,15));
            lo[i,j]=lo[j,i]=(interval[1]-diag[i][2]-diag[j][2])/2;
            hi[i,j]=hi[j,i]=(interval[2]-diag[i][1]-diag[j][1])/2;
        );
    );
    my(error_bound=vecmax(apply(vecsum,Vec((hi-lo)/2))));
    my(test=(hi+lo)/2-(1/8+error_bound)*matid(6));
    require(vecmin(vector(6,i,matdet(test[1..i,1..i])))>0,"height pairing lower bound failed");
    require(26*3<2^7 && 4*(2^76+1)^3<2^231 && 16*6^3<2^12,
        "unexpected coefficient or index bound");
};

ratio_twelve_check_period_bounds(f) = {
    my(centers=[-21185,-2021,-541-1031*I,-541+1031*I,1477-545*I,1477+545*I]/1000);
    kummer_check_period_disks(f,centers,1/1000,2/5,22);
    require(real(centers[2]-centers[1])-2/1000>19
        && vecmin(abs(imag(centers[3..6])))-1/1000>1/2,
        "unexpected real half-line estimates");
    require(4*(22/7)/(3*(2/5)^2)<27 && 22*27<600 && vecsum(abs(Vec(f)))==2289,
        "unexpected period bounds");
    require(24*600^3*2289^2/9<2^52 && 66<(33/4)^2
        && 2*(44*11/2+1)<512 && 2*(27+600)<2^11,
        "unexpected inverse period matrix or real logarithm bounds");
};

ratio_twelve_check_vogler(forms) = {
    my(k=9,D=5,growth=2^14,constant=210,log_V=2^38,norm_bound=2^11);
    require(substvec(forms[2..5],[k1,k2,k3,k4],[0,0,0,1])==[0,0,0,1],
        "Kummer duplication must fix the origin");
    require(2*(22/7)*2289/3<2^13 && 2*74+43/2<170 && 2*15+10==40,
        "unexpected bounds on analytic coordinate growth");
    require(log_V>128 && D*log_V>vecmax([growth*norm_bound^2*3^2,
        2*growth*norm_bound*3,growth+constant]),
        "unexpected size of the fixed logarithm parameters");
    require(2048>1296 && 38<11*D && 170<(2*k+1)!*2^(4*k),
        "unexpected coefficient height threshold");

    \\ Substitute log(21)<4 in the Chapter 7 bounds for the numerical constants.
    my(C7=28+16*(2*k+3)*4,C16=4*(4*k^2+23*k+27)+16*(16*k^2+34*k+14));
    my(C13=C7*C16*(2*k+3)!*(2*k+2)^(2*k),m=(2*k+1)!*2^(4*k));
    my(C11=(k+1)*(11/4+2*(2*k+3)*4)*C16+1);
    my(C3=C11+4*k^3+63*k^2+99*k+43+4*(48*k^3+150*k^2+136*k+34));
    require((2*k+1)*C13^(4*k+1)<2^6145*m && C3<2^32,"unexpected logarithm prefactor");
    require(2^6200*D^(4*k+2)*log_V^(2*k)<2^7000 &&
        7100/2>2049 && 2*7100<2^14 && 7000+14+4*19<7100,
        "unexpected cutoff arithmetic");
    require(1+6*2^7*512+512<2^19 && 3*2^7101+26<2^(2*(4957-1405)),
        "unexpected coefficient bound arithmetic");
};

{my(f=twelve_sextic,[g,base,G]=ratio_twelve_basis(f),r=Mod(y,subst(f,x,y)/9));
my(l=subst(deriv(f,x),x,r),forms=ratio_twelve_height_forms());
kummer_height_difference(forms,44,221);
kummer_check_flynn_coordinates(f,5184,43,10);
kummer_check_integral_cusp(f,12,27);
my(slopes=[-22,-106/5,-20/11,-34/21,-1]);
my(controls=concat(apply(t->my(z);require(issquare(subst(f,x,t),&z),"invalid slope");
    [0,1,t,192*t^2+18*t^3+6*abs(z)],slopes),[[0,0,1,1024]]));
require(vecmax(apply(K->vecmax(abs(kummer_primitive(K))),controls))<2^24
    && 2*(24+15)<128 && (27+15)+(10+15)<128,
    "unexpected canonical height bounds for the fixed logarithms");
for(i=1,#G,
    my(K2=substvec(forms[2..5],[k1,k2,k3,k4],controls[i]));
    require(K2[1] && K2/K2[1]==kummer_finite_pair(f,r,l,jac_mul(g,G[i],2)),
        "Kummer doubling disagrees with Cantor arithmetic");
);
ratio_twelve_check_pairing(f,forms,g,r,l,G);
my(orders=apply(p->ff_sieve_certified_order(f,p),[7,19]));
require(orders==[143,592] && gcd(orders)==1 && orders[1]%19 && orders[2]%7,
    "torsion order check failed");
ratio_twelve_check_period_bounds(f);
ratio_twelve_check_vogler(forms);
print("Ratio twelve: trivial torsion, height pairing above 1/8, covolume below 16, index below 2^1398.");
print("Ratio twelve: Flynn height error below 170 and fixed canonical heights below 128.");
print("Ratio twelve: period entries below 600 and inverse real period matrix row sums below 2^52.");
print("Ratio twelve: natural log of the earlier center below 2^7100 and basis coefficients below 2^4957 in magnitude for X >= 32.");}
