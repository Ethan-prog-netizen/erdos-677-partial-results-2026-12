\\ Load after the rank and collision-class verifiers.
\\ Flynn's Kummer quartics specialized to the ratio-two sextic.
\\ https://people.maths.ox.ac.uk/flynn/genus2/kummer/
default(recover, 0); \\ A failed check stops gp with exit status 1.

read("verify_677_genus2_arithmetic.gp");
read("verify_677_genus2_reduction.gp");
read("verify_677_genus2_height.gp");

ratio_two_height_forms() = {
    my(coefficients=[
        [0, 0, 0, -36, 1024, 0, 0, -64, 3600, 1, 0, 0, 0, -1152, -1296, 0, -4, 0, 6400, 0, 200, 1152, 0, -1504, -4608, 0, 0, 10752, -64, 4608, 0, -144, 6400, 14400, 1024],
        [0, 0, -108, 8192, -230400, 0, -128, 21600, -492544, 0, 0, -213696, -2304, -34816, 147456, 4, 0, 12800, -774144, 0, -6912, -428032, -19648, 101376, 1036800, 0, -8192, -101376, -36864, 409600, 1032192, -12800, 1695744, 96256, 1253376],
        [0, 0, 128, -3600, -60928, 4, 0, -6400, -119232, -500, 2304, 462848, 4096, 410112, 129600, 0, 800, -4608, -1395712, 0, -99168, 1755648, 9216, 2633600, 534528, 128, -18432, -2918400, -6400, 2598912, 462848, -14400, -1395712, -476928, 561152],
        [0, 4, 0, -12800, 313344, 0, 0, -9216, 96256, 0, -19648, 672768, -9216, 1036800, 36864, 0, 0, -8192, -129024, -128, -27648, 409600, 0, 2617344, -34816, -432, 12800, -2617344, 86400, -428032, -854784, 8192, -3096576, -1736704, -921600],
        [1, 0, 6400, -720000, 10962944, 0, 2304, -393216, 14639616, 2592, -820224, 32763904, -518400, 32477184, 2728192, 0, 5184, -755712, -827392, 9216, -3001600, 63221760, -1069056, 172855296, 19316736, 6400, -1916928, -32538624, -393216, 142295040, 52670464, -2880000, 38985728, 93947904, 73170944]
    ]);
    my(monomials=apply(kummer_monomial,kummer_exponents(4))~);
    apply(row->row*monomials,coefficients);
};

ratio_two_check_pairing(f,forms,g,r,l,G) = {
    my(change=[0,0,0,1;0,0,1,1;-1,1,2,2;1,0,-1,-1]);
    require(abs(matdet(change))==1 && vecmax(apply(vecsum,Vec(abs(change~))))==6,
        "unexpected basis change or coefficient bound");
    my(basis=vector(4,i,
        my(D=[1,0]);
        for(j=1,4,my(c=change[j,i],T=jac_mul(g,G[j],abs(c)));D=jac_add(g,D,if(c<0,jac_neg(T),T)));
        D;
    ));
    my(height=D->kummer_divisor_height_interval(f,forms,g,r,l,D,7,51,10));
    my(diag=apply(height,basis));
    my(lo=matrix(4,4),hi=matrix(4,4));
    for(i=1,4,
        [lo[i,i],hi[i,i]]=diag[i];
        for(j=i+1,4,
            my(interval=height(jac_add(g,basis[i],basis[j])));
            lo[i,j]=lo[j,i]=(interval[1]-diag[i][2]-diag[j][2])/2;
            hi[i,j]=hi[j,i]=(interval[2]-diag[i][1]-diag[j][1])/2;
        );
    );
    my(error_bound=vecmax(apply(vecsum,Vec((hi-lo)/2))));
    my(mid=(hi+lo)/2,test=mid-(1+error_bound)*matid(4));
    require(vecmin(vector(4,i,matdet(test[1..i,1..i])))>0,"height pairing lower bound failed");
    require(matdet(mid+error_bound*matid(4))<5^2,"unexpected covolume bound");
    require(6<2^3 && 4*(2^53+1)^3<2^162 && 5*4^2<2^7,
        "unexpected index bound");
};

ratio_two_check_period_bounds(f) = {
    my(centers=[-2494-1039*I,-2494+1039*I,-413-502*I,-413+502*I,1130-128*I,1130+128*I]/1000);
    kummer_check_period_disks(f,centers,1/1000,1/4,3);
    require(abs(imag(centers[1]))-1/1000>1 && abs(imag(centers[3]))-1/1000>1/2
        && abs(imag(centers[5]))-1/1000>1/8 && 3*(1/2)*(1/8)>1/6,
        "unexpected bounds on the real line");
    require(4*(22/7)/(3*(1/4)^2)<68 && 3*68<256
        && vecsum(abs(Vec(f)))==209 && 24*256^3*209^2/9<2^41
        && 12*6*6+2<512 && 2*(68+256)<2^10,
        "unexpected period or real logarithm bounds");
};

ratio_two_check_vogler(forms) = {
    my(k=7,D=5,growth=2^11,constant=144,log_V=2^33,norm_bound=2^10);
    require(substvec(forms[2..5],[k1,k2,k3,k4],[0,0,0,1])==[0,0,0,1],
        "Kummer duplication must fix the origin");
    require(2*(22/7)*209/3<2^9 && 2*51+27/2<116 && 2*10+8==28,
        "unexpected analytic coordinate growth");
    require(log_V>64 && D*log_V>vecmax([growth*norm_bound^2*3^2,
        2*growth*norm_bound*3,growth+constant]),
        "unexpected size of the fixed logarithm parameters");
    require(2048>100 && 33<11*D && 116<(2*k+1)!*2^(4*k),
        "unexpected coefficient height threshold");
    require(21*10^1101<2^3665 && 2^3665*D^(4*k+2)*log_V^(2*k)<2^4200
        && 4300/2>2049 && 2*4300<2^14 && 4200+14+4*15<4300,
        "unexpected cutoff arithmetic");
    require(1+4*2^3*512+512<2^15 && 3*2^4301+19<2^(2*(2810-658)),
        "unexpected coefficient bound arithmetic");
};

{my(f=9*x^6+32*x^5-100*x^3+32*x+36,entry=certificates[1]);
require(entry[1..2]==[1,2],"wrong rank certificate");
my([g,base,G]=jac_collision_basis(f,entry),r=Mod(y,subst(f,x,y)/9));
my(l=subst(deriv(f,x),x,r),forms=ratio_two_height_forms());
kummer_height_difference(forms,30,152);
kummer_check_flynn_coordinates(f,144,27,8);
kummer_check_integral_cusp(f,2,20);
my(slopes=[-4,-16/5,-1]);
require(slopes==entry[5]/genus2_model(1,2)[1],"unexpected generator order");
my(controls=concat(apply(t->my(z);require(issquare(subst(f,x,t),&z),"invalid slope");
    [0,1,t,32*t^2+18*t^3+6*abs(z)],slopes),[[0,0,1,256/9]]));
require(vecmax(apply(K->vecmax(abs(kummer_primitive(K))),controls))<2^9
    && 2*(9+10)<64 && (20+10)+(8+10)<64,
    "unexpected canonical height bounds for the fixed logarithms");
for(i=1,#G,
    my(K2=substvec(forms[2..5],[k1,k2,k3,k4],controls[i]));
    require(K2[1] && K2/K2[1]==kummer_finite_pair(f,r,l,jac_mul(g,G[i],2)),
        "Kummer doubling disagrees with Cantor arithmetic");
);
ratio_two_check_pairing(f,forms,g,r,l,G);
my(orders=apply(p->ff_sieve_certified_order(f,p),[7,17]));
require(orders==[143,372] && gcd(orders)==1 && orders[1]%17 && orders[2]%7,
    "torsion order check failed");
ratio_two_check_period_bounds(f);
ratio_two_check_vogler(forms);
print("Ratio two: trivial torsion, height pairing above 1, covolume below 5, index below 2^655.");
print("Ratio two: Flynn height error below 116 and fixed canonical heights below 64.");
print("Ratio two: period entries below 256 and inverse real period matrix row sums below 2^41.");
print("Ratio two: natural log of the earlier center below 2^4300 and basis coefficients below 2^2810 in magnitude for X >= 32.");}
