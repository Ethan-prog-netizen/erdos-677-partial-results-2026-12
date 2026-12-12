\\ Load after the rank and collision-class verifiers.
\\ The Kummer quartics specialize Flynn's tables to the ratio-six sextic.
\\ https://people.maths.ox.ac.uk/flynn/genus2/kummer/
default(recover, 0); \\ A failed check stops gp with exit status 1.

read("verify_677_genus2_arithmetic.gp");
read("verify_677_genus2_reduction.gp");
read("verify_677_genus2_height.gp");

ratio_six_height_forms() = {
    my(coefficients=[
        [0, 0, 0, -36, 9216, 0, 0, -192, 10800, 1, 0, 0, 0, -3456, -11664, 0, -4, 0, 57600, 0, 600, 3456, 0, -13536, -124416, 0, 0, 96768, -192, 124416, 0, -1296, 57600, 388800, 9216],
        [0, 0, -108, 73728, -2073600, 0, -384, 64800, -11308032, 0, 0, -1923264, -6912, -940032, 11943936, 4, 0, 115200, -6967296, 0, -20736, -11556864, -176832, -41554944, 27993600, 0, -73728, 41554944, -995328, 11059200, 75644928, -115200, 147972096, 2598912, 101523456],
        [0, 0, 384, -10800, -2640384, 4, 0, -57600, -1073088, -1500, 6912, 12496896, 36864, 24924672, 3499200, 0, 2400, -13824, -37684224, 0, -892512, 100735488, 248832, 71107200, 37988352, 384, -497664, -78796800, -57600, 189278208, 12496896, -388800, -37684224, -38631168, 158478336],
        [0, 4, 0, -115200, 2820096, 0, 0, -27648, 2598912, 0, -176832, 37905408, -248832, 27993600, 331776, 0, 0, -73728, -43628544, -384, -746496, 11059200, 0, 222621696, -940032, -3888, 115200, -222621696, 2332800, -11556864, -69237504, 73728, -250822656, -333545472, -74649600],
        [1, 0, 57600, -6480000, 589400064, 0, 6912, -10616832, -1643162112, 23328, -49849344, 2558324736, -13996800, 7246983168, 220983552, 0, 46656, -28035072, -258121728, 248832, -81043200, 8077086720, -75976704, 14001278976, 3101442048, 57600, -149962752, -2635628544, -10616832, 32985169920, 18025721856, -233280000, 30676672512, 23338948608, 48925016064]
    ]);
    my(monomials=apply(kummer_monomial,kummer_exponents(4))~);
    apply(row->row*monomials,coefficients);
};

ratio_six_check_pairing(f,forms,g,r,l,G) = {
    my(change=[1,0,1,0,0,0;-1,1,-1,0,1,0;-1,1,-1,0,0,0;
        2,-1,2,0,-1,1;-1,0,0,0,0,0;-3,1,-3,1,1,-1]);
    require(abs(matdet(change))==1 && vecmax(apply(vecsum,Vec(abs(change~))))==10,
        "unexpected basis change or coefficient bound");
    my(basis=vector(6,i,
        my(D=[1,0]);
        for(j=1,6,my(c=change[j,i],T=jac_mul(g,G[j],abs(c)));D=jac_add(g,D,if(c<0,jac_neg(T),T)));
        D;
    ));
    my(diag=apply(D->kummer_divisor_height_interval(f,forms,g,r,l,D,7,65,13),basis));
    my(lo=matrix(6,6),hi=matrix(6,6));
    for(i=1,6,
        [lo[i,i],hi[i,i]]=diag[i];
        for(j=i+1,6,
            my(interval=kummer_divisor_height_interval(f,forms,g,r,l,jac_add(g,basis[i],basis[j]),7,65,13));
            lo[i,j]=lo[j,i]=(interval[1]-diag[i][2]-diag[j][2])/2;
            hi[i,j]=hi[j,i]=(interval[2]-diag[i][1]-diag[j][1])/2;
        );
    );
    my(error_bound=vecmax(apply(vecsum,Vec((hi-lo)/2))));
    my(mid=(hi+lo)/2);
    my(test=mid-(1+error_bound)*matid(6));
    require(vecmin(vector(6,i,matdet(test[1..i,1..i])))>0,"height pairing lower bound failed");
    require(matdet(mid+error_bound*matid(6))<64^2,"unexpected covolume bound");
    require(10<2^4 && 4*(2^67+1)^3<2^204 && 64*6^3<2^14,
        "unexpected coefficient or index bound");
};

ratio_six_check_period_bounds(f) = {
    my(centers=[-10357,-2014,-486-810*I,-486+810*I,1339-374*I,1339+374*I]/1000);
    kummer_check_period_disks(f,centers,1/1000,3/5,11);
    require(real(centers[2]-centers[1])-2/1000>8
        && abs(imag(centers[3]))-1/1000>4/5
        && abs(imag(centers[5]))-1/1000>37/100
        && (3*(4/5)*(37/100))^2*8>4,
        "unexpected real half-line estimates");
    require(4*(22/7)/(3*(3/5)^2)<12 && 11*12<144 && vecsum(abs(Vec(f)))==825,
        "unexpected period bounds");
    require(24*144^3*825^2/9<2^43 && 33<6^2 && 2*(22*6+1)<512
        && 2*(12+144)<2^11,"unexpected inverse period or logarithm bounds");
};

ratio_six_check_vogler(forms) = {
    my(k=9,D=5,growth=2^12,constant=184,log_V=2^36,norm_bound=2^11);
    require(substvec(forms[2..5],[k1,k2,k3,k4],[0,0,0,1])==[0,0,0,1],
        "Kummer duplication must fix the origin");
    require(2*(22/7)*825/3<2^11 && 2*65+37/2<149 && 2*13+9==35,
        "unexpected bounds on analytic coordinate growth");
    require(log_V>128 && D*log_V>vecmax([growth*norm_bound^2*3^2,
        2*growth*norm_bound*3,growth+constant]),
        "unexpected size of the fixed logarithm parameters");
    require(2048>324 && 36<11*D && 149<(2*k+1)!*2^(4*k),
        "unexpected coefficient height threshold");

    \\ Substitute log(21)<4 in the Chapter 7 bounds for the numerical constants.
    my(C7=28+16*(2*k+3)*4,C16=4*(4*k^2+23*k+27)+16*(16*k^2+34*k+14));
    my(C13=C7*C16*(2*k+3)!*(2*k+2)^(2*k),m=(2*k+1)!*2^(4*k));
    my(C11=(k+1)*(11/4+2*(2*k+3)*4)*C16+1);
    my(C3=C11+4*k^3+63*k^2+99*k+43+4*(48*k^3+150*k^2+136*k+34));
    require((2*k+1)*C13^(4*k+1)<2^6145*m && C3<2^32,"unexpected logarithm prefactor");
    require(2^6200*D^(4*k+2)*log_V^(2*k)<2^6950 &&
        7050/2>2049 && 2*7050<2^14 && 6950+14+4*19<7050,
        "unexpected cutoff arithmetic");
    require(1+6*2^4*512+512<2^16 && 3*2^7051+23<2^(2*(4769-1242)),
        "unexpected coefficient bound arithmetic");
};

{my(f=9*x^6+96*x^5-300*x^3+96*x+324,entry=certificates[4]);
require(entry[1..2]==[1,6],"wrong rank certificate");
my([g,base,G]=jac_collision_basis(f,entry),r=Mod(y,subst(f,x,y)/9));
my(l=subst(deriv(f,x),x,r),forms=ratio_six_height_forms());
kummer_height_difference(forms,38,194);
kummer_check_flynn_coordinates(f,1296,37,9);
kummer_check_integral_cusp(f,6,24);
my(slopes=[-56/5,-11,-52/5,-16/9,-10/7]);
require(slopes==entry[5]/genus2_model(1,6)[1],"unexpected generator order");
my(controls=concat(apply(t->my(z);require(issquare(subst(f,x,t),&z),"invalid slope");
    [0,1,t,96*t^2+18*t^3+6*abs(z)],slopes),[[0,0,1,256]]));
require(vecmax(apply(K->vecmax(abs(kummer_primitive(K))),controls))<2^20
    && 2*(20+13)<128 && (24+13)+(8+13)<128,
    "unexpected canonical height bounds for the fixed logarithms");
for(i=1,#G,
    my(K2=substvec(forms[2..5],[k1,k2,k3,k4],controls[i]));
    require(K2[1] && K2/K2[1]==kummer_finite_pair(f,r,l,jac_mul(g,G[i],2)),
        "Kummer doubling disagrees with Cantor arithmetic");
);
ratio_six_check_pairing(f,forms,g,r,l,G);
my(orders=apply(p->ff_sieve_certified_order(f,p),[11,13]));
require(orders==[255,301] && gcd(orders)==1 && orders[1]%13 && orders[2]%11,
    "torsion order check failed");
ratio_six_check_period_bounds(f);
ratio_six_check_vogler(forms);
print("Ratio six: trivial torsion, height pairing above 1, covolume below 64, index below 2^1238.");
print("Ratio six: Flynn height error below 149 and fixed canonical heights below 128.");
print("Ratio six: period entries below 144 and inverse real period matrix row sums below 2^43.");
print("Ratio six: natural log of the earlier center below 2^7050 and basis coefficients below 2^4769 in magnitude for X >= 32.");}
