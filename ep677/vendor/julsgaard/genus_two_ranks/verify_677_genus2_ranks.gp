\\ Run with PARI/GP 2.17.4 or later. See the paper for the descent argument.
default(recover, 0); \\ A failed check stops gp with exit status 1.

require(ok, message) = if(!ok, error(message));

genus2_model(a, b) = {
    my(sextic = 25*(a*x^3-b)^2-16*(a*x^5-b)*(a*x-b));
    my(scale = 9*a/gcd(b,9));
    [scale, scale^6/(9*a^2)*subst(sextic,x,y/scale)];
};

local_data(nf, pr) = {
    my(e = pr.e, depth = if(pr.p == 2, 2*e+1, 1));
    my(uniformizer = nfbasistoalg(nf, idealappr(nf, Mat([pr,1]))));
    my(units = idealstar(nf, Mat([pr,depth]), 1));
    require(idealval(nf, uniformizer, pr) == 1, "not a uniformizer");
    [pr, uniformizer, units, select(i -> units.cyc[i]%2 == 0, [1..#units.cyc])];
};

local_squareclass(nf, place, value) = {
    my(v = idealval(nf, value, place[1]));
    my(unit = nfeltdiv(nf, value, nfeltpow(nf, place[2], v)));
    my(coordinates = ideallog(nf, unit, place[3]));
    concat([v%2], apply(i -> coordinates[i]%2, place[4]));
};

local_vector(nf, places, value) = {
    Mod(concat(apply(place -> local_squareclass(nf,place,value), places))~,2);
};

rational_classes(nf, places, p) = {
    if(p == 2, return(Mat(apply(q -> local_vector(nf,places,q), [-1,2,5]))));
    my(unit = 2);
    while(kronecker(unit,p) != -1, unit++);
    Mat(apply(q -> local_vector(nf,places,q), [p,unit]));
};

square_qp(value, p) = {
    if(value == 0, return(0));
    issquare(value+O(p^(valuation(value,p)+if(p == 2,3,1))));
};

certify_six_roots(f) = {
    require(poldegree(f) == 6 && polisirreducible(f), "sextic must be irreducible");
    my(disc = poldisc(f), five_cycle = 0, transposition = 0);
    forprime(p = 7, 151,
        if(disc%p == 0, next);
        my(degrees = apply(poldegree, Vec(factormod(f,p)[,1])));
        if(setsearch(Set(degrees),5), five_cycle = 1);
        if(setsearch(Set(degrees),2) && #select(d -> d%2 == 0, degrees) == 1,
            transposition = 1);
        if(five_cycle && transposition, return());
    );
    error("missing Frobenius witnesses for S6");
};

local_image(nf, theta, f, p, places, witnesses) = {
    my(rational = rational_classes(nf, places, p), rational_rank = matrank(rational));
    my(odd_factor = #select(place -> (place[1].e * place[1].f)%2 == 1, places)>0);
    my(common_quadratic = rational_rank < matsize(rational)[2]);
    my(target = rational_rank + #places - 1 + if(p == 2,2,0)
        - if(odd_factor || !common_quadratic,1,0));
    for(i = 1, #witnesses,
        require(square_qp(subst(f,y,witnesses[i]),p), "not a local point");
    );
    my(columns = apply(t -> local_vector(nf,places,t-theta), witnesses));
    my(image = if(#columns, matconcat([rational,Mat(columns)]), rational));
    require(matrank(image) == target, "incomplete local image");
    image;
};

selmer_rank_bound(L, theta, f, bad, witnesses) = {
    my(places = concat(apply(p -> idealprimedec(L,p), bad)));
    require(bnfcertify(L), "class group and unit certification failed");
    require(bnfsunit(L,places)[5][1]%2, "the localized class number is even");
    my(units = bnfunits(L,places)[1]);
    my(basis = apply(unit -> nfbasistoalg(L,nffactorback(L,unit[,1],lift(Mod(unit[,2],2)))), units));
    my(norms = apply(norm,basis));
    my(conditions = Mod(matrix(#bad+1,#basis,i,j,
        if(i == 1,norms[j]<0,valuation(norms[j],bad[i-1]))),2));
    for(i = 1, #bad,
        my(p = bad[i], data = apply(pr -> local_data(L,pr),idealprimedec(L,p)));
        my(image = local_image(L,theta,f,p,data,witnesses[i]));
        my(restriction = Mat(apply(w -> local_vector(L,data,w),basis)));
        conditions = matconcat([conditions; matker(image~)~*restriction]);
    );
    \\ Quotient by -1 and the bad primes, then add the one-dimensional kernel.
    #matker(conditions)-#bad;
};

independence_rank_bound(L, theta, f, points) = {
    my(conditions = matrix(0,#points), disc = poldisc(f));
    for(i = 1, #points,
        require(issquare(subst(f,y,points[i])), "not a rational point");
    );
    forprime(p = 7, 151,
        if(disc%p == 0, next);
        my(data = apply(pr -> local_data(L,pr),idealprimedec(L,p)));
        my(rational = rational_classes(L,data,p));
        my(restriction = Mat(apply(t -> local_vector(L,data,t-theta),points)));
        conditions = matconcat([conditions; matker(rational~)~*restriction]);
        if(matrank(conditions) == #points, return(#points+1));
    );
    error("the rational points did not certify the expected independence");
};

{certificates = [
    [1,2,[2,3,5],[[1],[9,-9,18],[]],[-36,-144/5,-9]],
    [1,3,[2,3,5],[[-1,2,-2],[3,-3],[]],[-87/5,-15,-7]],
    [1,4,[2,3,5],[[-1,2],[9,-9,-18],[]],[-180,-342/5,-306/5,-9]],
    [1,6,[2,3,5,7],[[1],[3,-3],[],[1,-3]],[-168/5,-33,-156/5,-16/3,-30/7]],
    [1,12,[2,3,5,11,13],[[-1,2],[3,-3],[],[3],[-3]],[-66,-318/5,-60/11,-34/7,-3]],
    [2,3,[2,3,5],[[2],[3,-3],[]],[-126,-93/5,-69/5,-15/2]]
];}

{for(i = 1, #certificates,
    [a,b,bad,witnesses,points] = certificates[i];
    [scale,f] = genus2_model(a,b);
    require(pollead(f) == 1 && denominator(f) == 1, "nonintegral monic sextic");
    reduced = polredabs(f,1);
    certify_six_roots(reduced[1]);
    descent_root = reduced[2];
    require(subst(f,y,descent_root) == 0, "wrong descent root");
    factors = factor(abs(poldisc(f)));
    actual_bad = Set(concat([2],select(p -> valuation(poldisc(f),p)>1,Vec(factors[,1]))));
    require(actual_bad == bad, "unexpected set of descent primes");
    L = bnfinit(reduced[1],1);
    upper = selmer_rank_bound(L,descent_root,f,bad,witnesses);
    lower = independence_rank_bound(L,descent_root,f,points);
    require(upper == lower, "rank bounds do not agree");
    print("Verified rank ",lower," at ratio ",b/a,".");
);}
