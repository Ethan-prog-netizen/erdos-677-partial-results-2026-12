\\ Load after verify_677_genus2_ranks.gp.
default(recover, 0); \\ A failed check stops gp with exit status 1.

defect_exponent(p, center) = {
    if(p == 2,
        my(n = (center-3)%4);
        return((n+5)\2-n\2+(n+5)\4-n\4-2);
    );
    my(n = (center-3)%3);
    (n+5)\3-n\3-1;
};

compatible_defects(a, b, p, X, Y) = {
    defect_exponent(p,Y)-defect_exponent(p,X) == valuation(b/a,p);
};

projective_slope(p, pair, modulus) = {
    if(pair[1]%p, [0,lift(Mod(pair[2],modulus)/pair[1])],
        [1,lift(Mod(pair[1],modulus)/pair[2])]);
};

modular_slope_disks(a, b, p, d, precision) = {
    my(period_depth = if(p == 2,2,1), scale = p^d, modulus = 1);
    my(solutions = [[0,0]], divisor = gcd(4,scale^2));
    my(poly = r -> r*(4+r^2*(-5*scale^2+r^2*scale^4))/divisor);
    for(j = 1, precision,
        my(next_modulus = modulus*p, children = List());
        for(i = 1, #solutions, for(u = 0, p-1, for(v = 0, p-1,
            my(A = solutions[i][1]+u*modulus, B = solutions[i][2]+v*modulus);
            if(A%p == 0 && B%p == 0, next);
            if(j+d >= period_depth && !compatible_defects(a,b,p,scale*A,scale*B), next);
            if((a*poly(B)-b*poly(A))%next_modulus == 0, listput(children,[A,B]));
        )));
        solutions = Vec(children);
        modulus = next_modulus;
    );
    Set(apply(pair -> projective_slope(p,pair,modulus), solutions));
};

stable_factors(L, places, value, precision) = {
    select(i -> (places[i][1].e)*(precision-valuation(4,places[i][1].p))
        > idealval(L,value,places[i][1]), [1..#places]);
};

match_disk(L, p, data, basis, candidates, cache, allowed, value, precision) = {
    my(stable = stable_factors(L,data,value,precision));
    if(#stable == 0,
        for(i = 1, #candidates, allowed[candidates[i]+1] = 1);
        return([cache,allowed]);
    );
    my(key = fromdigits(vector(#data,i,!!setsearch(stable,i)),2), restriction);
    if(!mapisdefined(cache,key,&restriction),
        my(places = vecextract(data,stable));
        my(projection = matker(rational_classes(L,places,p)~)~);
        my(images = projection*Mat(apply(w -> local_vector(L,places,w),basis)));
        restriction = [places,projection,images];
        mapput(cache,key,restriction);
    );
    my(target = restriction[2]*local_vector(L,restriction[1],value));
    for(i = 1, #candidates,
        my(mask = candidates[i]);
        if(allowed[mask+1], next);
        my(coordinates = Mod(vector(#basis,j,bittest(mask,j-1))~,2));
        if(restriction[3]*coordinates == target, allowed[mask+1] = 1);
    );
    [cache,allowed];
};

restrict_collision_classes(L, theta, scale, a, b, p, basis, candidates) = {
    my(precision = if(p == 2,9,6), depth = 8);
    my(data = apply(pr -> local_data(L,pr),idealprimedec(L,p)));
    my(cache = Map(), allowed = vector(2^#basis));
    if(compatible_defects(a,b,p,0,0),
        my(value = if(a%p,scale*b/a-theta,scale-theta*a/b));
        my(tail_precision = 2*depth-valuation(4,p));
        require(#stable_factors(L,data,value,tail_precision) == #data, "tail depth too small");
        [cache,allowed] = match_disk(L,p,data,basis,candidates,cache,allowed,value,tail_precision);
    );
    for(d = 0, depth-1,
        if(vecsum(allowed) == #candidates, break);
        my(disks = modular_slope_disks(a,b,p,d,precision));
        for(i = 1, #disks,
            my(value = if(disks[i][1] == 0,scale*disks[i][2]-theta,scale-theta*disks[i][2]));
            [cache,allowed] = match_disk(L,p,data,basis,candidates,cache,allowed,value,precision);
        );
    );
    select(mask -> allowed[mask+1], candidates);
};

{expected = [[1,2],[4],[2,4,13],[0,8,17,25],[8,17],[0,12]];
for(i = 1, #certificates,
    [a,b,bad,witnesses,points] = certificates[i];
    [scale,f] = genus2_model(a,b);
    reduced = polredabs(f,1);
    L = nfinit(reduced[1]);
    descent_root = reduced[2];
    basis = apply(t -> t-descent_root, points);
    candidates = [0..2^#basis-1];
    forprime(p = 2,3,
        candidates = restrict_collision_classes(L,descent_root,scale,a,b,p,basis,candidates);
    );
    require(candidates == expected[i], "unexpected collision class list");
    print("Verified collision class masks ",candidates," at ratio ",b/a,".");
);}
