\\ Load after verify_677_ratio_four_local.gp.
\\ The Kummer quartics specialize Flynn's tables to (f0,...,f6)=(144,64,0,-200,0,64,9).
\\ https://people.maths.ox.ac.uk/flynn/genus2/kummer/
default(recover, 0); \\ A failed check stops gp with exit status 1.

read("verify_677_genus2_reduction.gp");

read("verify_677_genus2_height.gp");

ratio_four_height_forms() = {
    my(coefficients=[
        [0, 0, 0, -36, 4096, 0, 0, -128, 7200, 1, 0, 0, 0, -2304, -5184, 0, -4, 0, 25600, 0, 400, 2304, 0, -6016, -36864, 0, 0, 43008, -128, 36864, 0, -576, 25600, 115200, 4096],
        [0, 0, -108, 32768, -921600, 0, -256, 43200, -3442688, 0, 0, -854784, -4608, -278528, 2359296, 4, 0, 51200, -3096576, 0, -13824, -3424256, -78592, -6672384, 8294400, 0, -32768, 6672384, -294912, 3276800, 15187968, -51200, 28901376, 770048, 20054016],
        [0, 0, 256, -7200, -736256, 4, 0, -25600, -476928, -1000, 4608, 3702784, 16384, 5179392, 1036800, 0, 1600, -9216, -11165696, 0, -396672, 21178368, 73728, 21068800, 7667712, 256, -147456, -23347200, -25600, 38043648, 3702784, -115200, -11165696, -7630848, 20414464],
        [0, 4, 0, -51200, 1253376, 0, 0, -18432, 770048, 0, -78592, 7999488, -73728, 8294400, 147456, 0, 0, -32768, -7593984, -256, -221184, 3276800, 0, 43646976, -278528, -1728, 51200, -43646976, 691200, -3424256, -13676544, 32768, -49545216, -45744128, -14745600],
        [1, 0, 25600, -2880000, 125640704, 0, 4608, -3145728, -109375488, 10368, -10358784, 508297216, -4147200, 967606272, 43651072, 0, 20736, -6561792, -45088768, 73728, -24012800, 1213562880, -15335424, 2765684736, 441188352, 25600, -29786112, -520617984, -3145728, 4376494080, 1861943296, -46080000, 2662203392, 3062956032, 4355784704]
    ]);
    my(monomials=apply(kummer_monomial,kummer_exponents(4))~);
    apply(row->row*monomials,coefficients);
};

ratio_four_check_period_bounds(f) = {
    my(centers=[-6604,-2114,-458-691*I,-458+691*I,1261-279*I,1261+279*I]/1000);
    kummer_check_period_disks(f,centers,1/1000,1/2,7);
    require(16*(22/7)/3<17 && 7*17<120 && vecsum(abs(Vec(f)))==481,
        "unexpected archimedean integral bounds");
    require(24*120^3*481^2/9<2^40 && 2400+241<2^12,
        "unexpected inverse period matrix or coefficient bound");
};

ratio_four_check_logarithm_parameters(forms) = {
    my(k=8,D=5,growth=2^12,constant=168,log_V=2^36,logarithm_norm=960);
    require(substvec(forms[2..5],[k1,k2,k3,k4],[0,0,0,1])==[0,0,0,1],
        "Kummer duplication must fix the normalized origin");
    require(2*(22/7)*481/3<1024 && 33+135==constant,
        "unexpected analytic coordinate bounds");
    require(D*log_V>vecmax([growth*logarithm_norm^2*3^2,
        2*growth*logarithm_norm*3,growth+constant]) && log_V>64,
        "unexpected size of the fixed logarithm parameters");
    require(2048>200 && 36<11*D && 135<(2*k+1)!*2^(4*k),
        "unexpected coefficient height threshold");

    require(46*10^1447<2^4820 && 2^4820*D^(4*k+2)*log_V^(2*k)<2^5500,
        "unexpected total prefactor");
    require(5600/2>2049 && 2*5600<2^14 && 5500+14+4*17<5600
        && 3*2^5601+22<2^(2*(3745-943)), "unexpected cutoff arithmetic");
};

{my(f=four_sextic,[g,base,G]=ratio_four_enlarged_basis(f),r=Mod(y,subst(f,x,y)/9));
my(l=subst(deriv(f,x),x,r),forms=ratio_four_height_forms());
kummer_height_difference(forms,36,177);
kummer_check_flynn_coordinates(f,576,33,9);
kummer_check_integral_cusp(f,4,29);
require(forms[1]!=0 && 4*(2^61+1)^3<2^186 && 16*5^5<2^16,
    "unexpected Kummer height count or index bound");
my(slopes=[1,-38/5,-34/5,-1]);
my(controls=concat(apply(t->my(z);require(issquare(subst(f,x,t),&z),"invalid slope");
    [0,1,t,64*t^2+18*t^3+6*abs(z)],slopes),[[0,0,1,1024/9]]));
require(vecmax(apply(K->vecmax(abs(kummer_primitive(K))),controls))<2^23
    && 2*(23+12)*(3/4)<64,"unexpected canonical height bounds for the enlarged basis");
for(i=1,#G,
    my(K2=substvec(forms[2..5],[k1,k2,k3,k4],controls[i]));
    require(K2[1] && K2/K2[1]==kummer_finite_pair(f,r,l,jac_mul(g,G[i],2)),
        "Kummer doubling disagrees with Cantor arithmetic");
);

my(change=[-1,0,-1,2,-6;0,0,0,0,1;0,1,-1,1,-1;-1,2,-4,3,-6;1,-1,2,-2,4]);
require(abs(matdet(change))==1,"the changes must preserve the subgroup");
my(basis=vector(5,i,
    my(D=[1,0]);
    for(j=1,5,
        my(c=change[j,i],T=jac_mul(g,G[j],abs(c)));
        D=jac_add(g,D,if(c<0,jac_neg(T),T));
    );
    D;
));
my(diagonal=apply(D->kummer_height_interval(forms,kummer_finite_pair(f,r,l,D),6,59,12),basis));
require(diagonal[1][2]<1 && vecmax(apply(h->h[2],diagonal[2..5]))<2,
    "unexpected upper bounds for the basis heights");
my(lo=matrix(5,5,i,j),hi=matrix(5,5,i,j));
for(i=1,5,
    [lo[i,i],hi[i,i]]=diagonal[i];
    for(j=i+1,5,
        my(S=kummer_finite_pair(f,r,l,jac_add(g,basis[i],basis[j])));
        my(interval=kummer_height_interval(forms,S,6,59,12));
        lo[i,j]=lo[j,i]=(interval[1]-diagonal[i][2]-diagonal[j][2])/2;
        hi[i,j]=hi[j,i]=(interval[2]-diagonal[i][1]-diagonal[j][1])/2;
    );
);
my(mid=(hi+lo)/2,error_bound=vecmax(apply(vecsum,Vec((hi-lo)/2))));
my(test=mid-(1/4+error_bound)*matid(5));
require(vecmin(vector(5,i,matdet(test[1..i,1..i])))>0,"height pairing lower bound failed");
my(orders=apply(p->ff_sieve_certified_order(f,p),[7,19]));
require(orders==[143,478] && gcd(orders)==1 && orders[1]%19 && orders[2]%7,"torsion order check failed");
require((14/13)^5<3/2 && 5*(1-(13/14)^2)>1/2 && 1/4-80/32^2>1/9 && -1/2+8/32^2<0,
    "archimedean inequalities failed");
ratio_four_check_period_bounds(f);
ratio_four_check_logarithm_parameters(forms);
print("Ratio four: trivial torsion, height pairing lower bound 1/4 and subgroup covolume less than 4 and index less than 2^938, with base-two heights.");
print("Ratio four: Flynn height error less than 135 and all fixed canonical heights less than 64.");
print("Ratio four: period entries less than 120, inverse real period matrix row sums less than 2^40.");
print("Ratio four: natural log of the earlier center less than 2^5600 and enlarged-basis coefficients less than 2^3745 in magnitude for X >= 32.");}
