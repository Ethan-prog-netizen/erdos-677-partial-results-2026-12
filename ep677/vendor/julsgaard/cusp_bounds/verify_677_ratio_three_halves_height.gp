\\ Load after the rank and collision-class verifiers.
\\ Flynn's Kummer quartics specialized to the ratio-three-halves sextic.
\\ https://people.maths.ox.ac.uk/flynn/genus2/kummer/
default(recover, 0); \\ A failed check stops gp with exit status 1.

read("verify_677_genus2_arithmetic.gp");
read("verify_677_genus2_reduction.gp");
read("verify_677_genus2_height.gp");

ratio_three_halves_height_forms() = {
    my(coefficients=[
        [0, 0, 0, -144, 9216, 0, 0, -192, 43200, 1, 0, 0, 0, -13824, -11664, 0, -4, 0, 57600, 0, 600, 13824, 0, -13536, -31104, 0, 0, 96768, -192, 31104, 0, -324, 57600, 97200, 9216],
        [0, 0, -432, 73728, -8294400, 0, -384, 259200, -15040512, 0, 0, -7693056, -27648, -940032, 2985984, 4, 0, 115200, -27869184, 0, -82944, -11556864, -176832, 12939264, 27993600, 0, -73728, -12939264, -248832, 11059200, 22643712, -115200, 32016384, 2598912, 25380864],
        [0, 0, 384, -43200, -774144, 4, 0, -57600, -4292352, -1500, 27648, 12496896, 36864, 10119168, 3499200, 0, 2400, -55296, -37684224, 0, -892512, 44623872, 62208, 71107200, 11985408, 384, -124416, -78796800, -57600, 57272832, 12496896, -97200, -37684224, -9657792, 7312896],
        [0, 4, 0, -115200, 11280384, 0, 0, -110592, 2598912, 0, -176832, 17252352, -62208, 27993600, 1327104, 0, 0, -73728, 4644864, -384, -186624, 11059200, 0, 50678784, -940032, -972, 115200, -50678784, 583200, -11556864, -17309376, 73728, -62705664, -31214592, -18662400],
        [1, 0, 57600, -25920000, 1149272064, 0, 27648, -10616832, 2026985472, 23328, -20238336, 2737483776, -13996800, 2114076672, 220983552, 0, 46656, -22560768, 100196352, 62208, -81043200, 5434490880, -23970816, 14001278976, 1521856512, 57600, -39979008, -2635628544, -10616832, 8992788480, 3513839616, -58320000, 1652908032, 5595858432, 3575384064]
    ]);
    my(monomials=apply(kummer_monomial,kummer_exponents(4))~);
    apply(row->row*monomials,coefficients);
};

ratio_three_halves_check_pairing(f,forms,g,r,l,G) = {
    my(change=[1,0,1,0,1;0,0,0,0,1;1,0,0,0,0;0,0,0,1,0;1,-1,1,-1,0]);
    require(abs(matdet(change))==1 && vecmax(apply(vecsum,Vec(abs(change~))))==4,
        "unexpected basis change or coefficient bound");
    my(basis=vector(5,i,
        my(D=[1,0]);
        for(j=1,5,my(c=change[j,i],T=jac_mul(g,G[j],abs(c)));D=jac_add(g,D,if(c<0,jac_neg(T),T)));
        D;
    ));
    my(height=D->kummer_divisor_height_interval(f,forms,g,r,l,D,7,63,12));
    my(diag=apply(height,basis),upper=[9/4,11/4,13/4,5,15/2]);
    require(vecmin(vector(5,i,upper[i]-diag[i][2]))>0 && vecprod(upper)<32^2,
        "unexpected reduced-basis height or covolume bounds");
    my(lo=matrix(5,5),hi=matrix(5,5));
    for(i=1,5,
        [lo[i,i],hi[i,i]]=diag[i];
        for(j=i+1,5,
            my(interval=height(jac_add(g,basis[i],basis[j])));
            lo[i,j]=lo[j,i]=(interval[1]-diag[i][2]-diag[j][2])/2;
            hi[i,j]=hi[j,i]=(interval[2]-diag[i][1]-diag[j][1])/2;
        );
    );
    my(error_bound=vecmax(apply(vecsum,Vec((hi-lo)/2))));
    my(test=(hi+lo)/2-(1/2+error_bound)*matid(5));
    require(vecmin(vector(5,i,matdet(test[1..i,1..i])))>0,"height pairing lower bound failed");
    require(4*(2^65+1)^3<2^198 && 32^2*5^5<2^22,
        "unexpected index bound");
};

ratio_three_halves_check_period_bounds(f) = {
    my(centers=[-2012-1273*I,-2012+1273*I,-397-429*I,-397+429*I,1076-72*I,1076+72*I]/1000);
    kummer_check_period_disks(f,centers,1/1000,1/16,3,1/2);
    require(abs(imag(centers[1]))-1/1000>1 && abs(imag(centers[3]))-1/1000>2/5
        && abs(imag(centers[5]))-1/1000>7/100 && 6*(2/5)*(7/100)>1/6,
        "unexpected bounds on the real line");
    require(2*(22/7)*(5/4)/(6*(1/16)^2)<336 && 3*336<1024
        && vecsum(abs(Vec(f)))==609 && 24*1024^3*609^2/9<2^50
        && 12*6*6+2<512 && 2*(336+1024)<2^12,
        "unexpected period or real logarithm bounds");
};

ratio_three_halves_check_vogler(forms) = {
    my(k=8,D=5,growth=2^12,constant=177,log_V=2^38,norm_bound=2^12);
    require(substvec(forms[2..5],[k1,k2,k3,k4],[0,0,0,1])==[0,0,0,1],
        "Kummer duplication must fix the origin");
    require(2*(22/7)*609/3<2^11 && 2*63+35/2<144 && 2*12+9==33,
        "unexpected analytic coordinate growth");
    require(log_V>64 && D*log_V>vecmax([growth*norm_bound^2*3^2,
        2*growth*norm_bound*3,growth+constant]),
        "unexpected size of the fixed logarithm parameters");
    require(2048>300 && 38<11*D && 144<(2*k+1)!*2^(4*k),
        "unexpected coefficient height threshold");
    require(46*10^1447<2^4820 && 2^4820*D^(4*k+2)*log_V^(2*k)<2^5510
        && 5620/2>2049 && 2*5620<2^14 && 5510+14+4*17<5620,
        "unexpected cutoff arithmetic");
    require(1+5*2^3*512+512<2^15 && 3*2^5621+23<2^(2*(3816-1004)),
        "unexpected coefficient bound arithmetic");
};

{my(f=36*x^6+96*x^5-300*x^3+96*x+81,entry=certificates[6]);
require(entry[1..2]==[2,3],"wrong rank certificate");
my([g,base,G]=jac_collision_basis(f,entry),r=Mod(y,subst(f,x,y)/36));
my(l=subst(deriv(f,x),x,r),forms=ratio_three_halves_height_forms());
kummer_height_difference(forms,36,189);
kummer_check_flynn_coordinates(f,1296,35,9);
kummer_check_rational_ratio_cusp(f,2,3,3,32);
my(slopes=[-21,-31/10,-23/10,-5/4]);
require(slopes==entry[5]/genus2_model(2,3)[1],"unexpected generator order");
my(controls=concat(apply(t->my(z);require(issquare(subst(f,x,t),&z),"invalid slope");
    [0,1,t,96*t^2+72*t^3+12*abs(z)],slopes),[[0,0,1,64]]));
require(vecmax(apply(K->vecmax(abs(kummer_primitive(K))),controls))<2^16
    && 2*(16+12)<64 && (32+12)+(6+12)<64,
    "unexpected canonical height bounds for the fixed logarithms");
for(i=1,#G,
    my(K2=substvec(forms[2..5],[k1,k2,k3,k4],controls[i]));
    require(K2[1] && K2/K2[1]==kummer_finite_pair(f,r,l,jac_mul(g,G[i],2)),
        "Kummer doubling disagrees with Cantor arithmetic");
);
ratio_three_halves_check_pairing(f,forms,g,r,l,G);
my(orders=apply(p->ff_sieve_certified_order(f,p),[7,19]));
require(orders==[143,592] && gcd(orders)==1 && orders[1]%19 && orders[2]%7,
    "torsion order check failed");
ratio_three_halves_check_period_bounds(f);
ratio_three_halves_check_vogler(forms);
print("Ratio three halves: trivial torsion, height pairing above 1/2, covolume below 32, index below 2^1001.");
print("Ratio three halves: Flynn height error below 144 and fixed canonical heights below 64.");
print("Ratio three halves: period entries below 1024 and inverse real period matrix row sums below 2^50.");
print("Ratio three halves: natural log of the earlier center below 2^5620 and basis coefficients below 2^3816 in magnitude for X >= 32.");}
