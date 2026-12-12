\\ Shared Cantor arithmetic and odd-prime halving for the genus-two certificates.
default(recover, 0); \\ A failed check stops gp with exit status 1.

jac_add(g,P,Q) = {
    my([U,V]=P,[S,T]=Q);
    if(poldegree(U)==0,return(Q));
    if(poldegree(S)==0,return(P));
    my([a,b,d]=gcdext(U,S),[c,e0,e]=gcdext(d,V+T));
    my(lead=pollead(e));
    e/=lead; c/=lead; e0/=lead;
    my(A=U*S/e^2, B=lift(Mod((c*a*U*T+c*b*S*V+e0*(V*T+g))/e,A)));
    while(poldegree(A)>2,
        A=(g-B^2)/A; A/=pollead(A);
        B=lift(Mod(-B,A));
    );
    if(poldegree(A)==0,[1,0],[A,B]);
};
jac_neg(P) = [P[1],-P[2]];
jac_mul(g,P,n) = {
    my(Q = [1,0]);
    while(n > 0,
        if(n%2,Q=jac_add(g,Q,P));
        n \= 2;
        if(n,P=jac_add(g,P,P));
    );
    Q;
};
jac_point_odd(t,z,r,l) = if(t==r,[1,0],[x-l/(t-r),l^2*z/(t-r)^3]);

jac_monic_model(f, root) = {
    my(leading=subst(deriv(f,x),x,root));
    [x^5+Polrev(vector(5,i,my(j=7-i);subst(derivn(f,j,x)/j!,x,root)*leading^(j-2)),x),leading];
};

jac_collision_basis(f, entry) = {
    my(a=entry[1],b=entry[2],scale=genus2_model(a,b)[1]);
    my(root=Mod(y,subst(f,x,y)/(9*a^2)),[g,l]=jac_monic_model(f,root));
    my(base=[x,3*a*l^2],negative=jac_neg(base));
    my(gens=apply(t->my(z);
        require(issquare(subst(f,x,t),&z),"invalid collision-curve generator");
        jac_add(g,jac_point_odd(t,abs(z),root,l),negative),
    entry[5]/scale));
    [g,base,concat(gens,[jac_add(g,negative,negative)])];
};

jac_coefficient_bits(mask,rank) = vector(rank,i,bittest(mask,i-1));

jac_parities(masks,rank) = {
    apply(m->jac_coefficient_bits(m,rank),concat(masks,apply(m->m+2^(rank-1),masks)));
};

jac_parity_sum(g,base,gens,bits) = {
    my(D=base);
    for(i=1,#gens,if(bits[i],D=jac_add(g,D,gens[i])));
    D;
};

polynomial_part_3(f, degree) = Polrev(vector(degree+1,i,polcoef(f,i-1)),x);
remainder_3(f, g) = divrem(f,g)[2];
coefficients_3(f, count) = vector(count,i,polcoef(f,i-1))~;

q3_square(value) = {
    my(v = valuation(value,3));
    require(nonzero_3(value), "need a nonzero 3-adic leading term");
    v%2 == 0 && lift(value/3^v+O(3)) == 1;
};

lower_valuation_3(value) = min(valuation(value,3),padicprec(value,3));
nonzero_3(value) = valuation(value,3) < padicprec(value,3);

split_coordinates_3(f, factors) = {
    concat(apply(q -> Vec(coefficients_3(remainder_3(f,q),poldegree(q))), factors))~;
};

certified_factors_3(f, degrees) = {
    my(data = factorpadic(f,3,90), factors = Vec(data[,1]));
    require(apply(poldegree,factors) == degrees && Vec(data[,2]) == vector(#degrees,i,1),
        "unexpected factor degrees");
    factors = apply(q -> x^poldegree(q)+polynomial_part_3(q/pollead(q),poldegree(q)-1), factors);
    my(error = f-prod(i=1,#factors,factors[i]), precision = 80);
    require(vecmin(apply(c -> lower_valuation_3(c), Vec(error,-6))) >= precision,
        "factorization precision failed");
    my(loss = 0);
    for(i=1,#factors,
        require(vecmin(apply(c -> lower_valuation_3(c),Vec(factors[i]))) >= 0,
            "factor coefficients must be integral");
        for(j=i+1,#factors,
            my(resultant = polresultant(factors[i],factors[j]));
            require(nonzero_3(resultant), "uncertain factor resultant");
            loss += valuation(resultant,3);
        );
    );
    require(2*loss < precision, "Hensel factorization condition failed");
    factors = apply(q -> x^poldegree(q)+Polrev(vector(poldegree(q),i,
        lift(polcoef(q,i-1))+O(3^(precision-loss))),x), factors);
    factors;
};

point_difference_3(P, Q) = {
    my(U = (x-P[1])*(x-Q[1]));
    my(V = (P[2]+Q[2])/(P[1]-Q[1])*(x-Q[1])-Q[2]);
    [U,V];
};

model_point_3(t, z, r, leading) = [leading/(t-r),leading^2*z/(t-r)^3];

half_polynomial_3(D, f, factors, crt_inverse, factor_square_root) = {
    my([U,V] = D, roots = apply(q -> factor_square_root(U,q), factors));
    if(#select(c -> c[1] == 0, roots), return(0));
    for(mask = 0, 2^(#factors-1)-1,
        my(pieces = vector(#factors,j, (-1)^bittest(mask,j-1)*roots[j][2]));
        my(parts = concat(vector(#factors,j,Vec(coefficients_3(pieces[j],poldegree(factors[j])))))~);
        my(w = Polrev(Vec(crt_inverse*parts),x));
        my(columns = vector(3,k,remainder_3(w*x^(k-1),f)));
        my(M = matrix(2,2,i,j,polcoef(columns[j],5-i)));
        if(!nonzero_3(matdet(M)), next);
        my(b = [-polcoef(columns[3],4),1-polcoef(columns[3],3)]~);
        my(A = x^2+Polrev(Vec(M^-1*b),x));
        my(B = x^3+polynomial_part_3(remainder_3(w*A,f),2));
        my(c = polcoef(B^2-A^2*U,5));
        if(!nonzero_3(c) || !q3_square(1/c), next);
        my(tangent = sqrt(1/c)*B);
        my(sign_test = polresultant(U,tangent)/polresultant(U,V));
        require(nonzero_3(sign_test) && valuation(sign_test,3) == 0, "lost precision in the sign test");
        if(lift(sign_test+O(3)) != 1, next);
        if(!nonzero_3(polresultant(A,f)), next);
        return(A);
    );
    0;
};

factor_square_root_3(value, factor) = {
    my(w = remainder_3(value,factor));
    if(poldegree(factor) == 1,
        my(c = polcoef(w,0));
        return(if(q3_square(c),[1,sqrt(c)],[0,0]));
    );
    my(alpha = polcoef(factor,1), D = poldisc(factor));
    my(b = polcoef(w,1)/2, a = polcoef(w,0)-alpha*b);
    my(d = valuation(D,3), v = valuation(a,3), m = valuation(b,3));
    require(nonzero_3(D) && d%2 == 1, "expected a ramified quadratic factor");
    if(nonzero_3(b) && 2*m+d < 2*lower_valuation_3(a), return([0,0]));
    require(nonzero_3(a) && 2*v < 2*lower_valuation_3(b)+d, "ambiguous dominant term");
    \\ The normalized uniformizer has square D/3^(d-1).
    if(lift(a/(D/3^(d-1))^v+O(3)) != 1, return([0,0]));
    my(R = sqrt(a^2-D*b^2));
    if(lift(R/a+O(3)) != 1, R = -R);
    my(A, B);
    if(q3_square(a),
        A = sqrt((a+R)/2); B = b/(2*A);
    ,
        B = sqrt((a+R)/(2*D)); A = b/(2*B);
    );
    [1,A+B*(2*x+alpha)];
};

jac_localize_polynomial_3(A,r) = Polrev(vector(if(A==0,1,poldegree(A)+1),i,subst(lift(polcoef(A,i-1)),y,r)),x);
jac_localize_divisor_3(D,r) = apply(A->jac_localize_polynomial_3(A,r),D);
jac_subtract_point_3(D,P,g) = {
    my([U,V]=D,[S,T]=P);
    if(poldegree(U)==0,return(jac_neg(P)));
    if(poldegree(S)==0,return(D));
    my(t=-polcoef(S,0),val=subst(U,x,t));
    require(nonzero_3(val),"shared abscissa in point subtraction");
    my(W=V+U*(-T-subst(V,x,t))/val,U0=U*S);
    if(poldegree(U0)==2,return([U0,W]));
    my(A=divrem(g-W^2,U0)[1]);
    A/=pollead(A);
    [A,divrem(-W,A)[2]];
};
