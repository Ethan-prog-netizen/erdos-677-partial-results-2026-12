\\ Precision arithmetic in a number field at its unique prime above 2.
default(recover, 0); \\ A failed check stops gp with exit status 1.

dy_v(a) = if(a == 0,oo,idealval(dy_field,a,dy_place));

dy_mod_coordinate(c,k) = {
    if(c == 0, return(0));
    my(d = max(0,-valuation(c,2)));
    if(k+d <= 0, return(0));
    my(q = c*2^d, m = 2^(k+d));
    lift(Mod(numerator(q),m)/denominator(q))/2^d;
};

dy_mod(a,k) = {
    if(a == 0, return(0));
    nfbasistoalg(dy_field,apply(c -> dy_mod_coordinate(c,k),nfalgtobasis(dy_field,a)));
};

dy_ball(a, precision=oo) = {
    if(precision != oo, a = dy_mod(a,ceil(precision/dy_e)));
    [a,precision,min(dy_v(a),precision)];
};

dy_nonzero(a) = a[3] < a[2];
dy_neg(a) = [-a[1],a[2],a[3]];
dy_add(a,b) = dy_ball(a[1]+b[1],min(a[2],b[2]));
dy_sub(a,b) = dy_add(a,dy_neg(b));
dy_bound_add(a,b) = if(a==oo || b==oo,oo,a+b);
dy_mul(a,b) = dy_ball(a[1]*b[1],min(dy_bound_add(a[2],b[3]),dy_bound_add(b[2],a[3])));
dy_inv(a) = {
    require(dy_nonzero(a),"division by a locally uncertified value");
    dy_ball(1/a[1],dy_bound_add(a[2],-2*a[3]));
};
dy_div(a,b) = dy_mul(a,dy_inv(b));
dy_pow(a,n) = {
    my(result = dy_ball(1));
    for(i=1,n, result = dy_mul(result,a));
    result;
};

dy_bits(a) = {
    require(dy_nonzero(a) && a[2]>a[3]+2*dy_e,"insufficient square-class precision");
    my(c = ideallog(dy_field,a[1]/dy_pi^a[3],dy_units));
    concat([a[3]%2],Vec(vecextract(c,select(i -> dy_units.cyc[i]%2==0,[1..#c]))%2));
};

dy_sqrt(a) = {
    require(vecsum(dy_bits(a)) == 0,"expected a dyadic square");
    my(v = a[3], unit = dy_mod(a[1]/dy_pi^v,100));
    my(log = ideallog(dy_field,unit,dy_units));
    my(root = prod(i=1,#log,nfbasistoalg(dy_field,dy_units.gen[i])^(if(dy_units.cyc[i]%2,lift(Mod(log[i],dy_units.cyc[i])/2),log[i]/2))));
    require(dy_v(root^2-unit)>2*dy_e,"invalid square-root seed");
    while(dy_v(root^2-unit)<200,
        root = dy_mod((root+unit/root)/2,100);
    );
    root *= dy_pi^(v/2);
    my(error = min(a[2],dy_v(root^2-a[1])), derivative = dy_v(2*root));
    require(error>2*derivative,"insufficient Hensel precision for a square root");
    dy_ball(root,dy_bound_add(error,-derivative));
};

dy_coeff(a,i) = if(i<=#a,a[i],dy_ball(0));

dy_poly_add(a,b) = vector(max(#a,#b),i,dy_add(dy_coeff(a,i),dy_coeff(b,i)));
dy_poly_sub(a,b) = dy_poly_add(a,apply(dy_neg,b));
dy_poly_scale(a,b) = apply(c -> dy_mul(c,b),a);

dy_poly_mul(a,b) = {
    my(result = vector(#a+#b-1,i,dy_ball(0)));
    for(i=1,#a,for(j=1,#b,
        result[i+j-1] = dy_add(result[i+j-1],dy_mul(a[i],b[j]));
    ));
    result;
};

dy_eval(a,t) = {
    my(result = dy_ball(0));
    forstep(i=#a,1,-1, result = dy_add(dy_mul(result,t),a[i]));
    result;
};

dy_divrem(a,b) = {
    my(result = vector(max(0,#a-#b+1),i,dy_ball(0)), inverse = dy_inv(b[#b]));
    forstep(i=#result,1,-1,
        result[i] = dy_mul(a[i+#b-1],inverse);
        for(j=1,#b-1, a[i+j-1] = dy_sub(a[i+j-1],dy_mul(result[i],b[j])));
    );
    [result,vector(#b-1,i,dy_coeff(a,i))];
};

dy_rem(a,b) = dy_divrem(a,b)[2];
dy_from_poly(a) = vector(if(a==0,1,poldegree(a)+1),i,dy_ball(polcoef(a,i-1)));

dy_root(seed, f) = {
    my(r = seed, derivative = deriv(f,y));
    while(dy_v(subst(f,y,r))<210,
        r = dy_mod(r-subst(f,y,r)/subst(derivative,y,r),105);
    );
    my(v = dy_v(subst(f,y,r)), d = dy_v(subst(derivative,y,r)));
    require(v>2*d && v-d>=50 && dy_v(seed-r)>=50,"root left its certified Hensel disk");
    dy_ball(r,v-d);
};

dy_lagrange(roots,i) = {
    my(numerator = [dy_ball(1)], denominator = dy_ball(1));
    for(j=1,#roots,
        if(j==i,next);
        numerator = dy_poly_mul(numerator,[dy_neg(roots[j]),dy_ball(1)]);
        denominator = dy_mul(denominator,dy_sub(roots[i],roots[j]));
    );
    dy_poly_scale(numerator,dy_inv(denominator));
};

dy_quadratic_norm(U,T) = {
    my([a,b] = dy_rem(T,U));
    dy_add(dy_sub(dy_pow(a,2),dy_mul(dy_mul(a,b),U[2])),dy_mul(dy_pow(b,2),U[1]));
};

dy_half(U,V,model,roots,lagrange,return_divisor=0) = {
    require(#U==3 && dy_nonzero(dy_sub(dy_pow(U[2],2),dy_mul(dy_ball(4),U[1]))),
        "expected two distinct abscissae");
    my(pieces = apply(t -> dy_sqrt(dy_eval(U,t)),roots));
    for(mask=0,15,
        my(w = [dy_ball(0)]);
        for(i=1,5,
            my(c = if(bittest(mask,i-1),dy_neg(pieces[i]),pieces[i]));
            w = dy_poly_add(w,dy_poly_scale(lagrange[i],c));
        );
        my(cols = vector(3,i,dy_rem(concat(vector(i-1,j,dy_ball(0)),w),model)));
        my(a = cols[1][5], b = cols[2][5], c = cols[1][4], d = cols[2][4]);
        my(v = dy_neg(cols[3][5]), u = dy_sub(dy_ball(1),cols[3][4]));
        my(det = dy_sub(dy_mul(a,d),dy_mul(b,c)));
        if(!dy_nonzero(det),next);
        my(A = [dy_div(dy_sub(dy_mul(v,d),dy_mul(b,u)),det),
            dy_div(dy_sub(dy_mul(a,u),dy_mul(v,c)),det),dy_ball(1)]);
        my(B = concat(dy_rem(dy_poly_mul(w,A),model)[1..3],[dy_ball(1)]));
        my(scale = dy_poly_sub(dy_poly_mul(B,B),dy_poly_mul(dy_poly_mul(A,A),U))[6]);
        if(!dy_nonzero(scale) || vecsum(dy_bits(scale)),next);
        my(T = dy_poly_scale(B,dy_sqrt(dy_inv(scale))));
        my(sign = dy_div(dy_quadratic_norm(U,T),dy_quadratic_norm(U,V)));
        if(dy_sub(sign,dy_ball(1))[3]>dy_e,
            if(!return_divisor,return(A));
            my(W=dy_rem(T,U));
            if(#select(dy_nonzero,dy_poly_add(W,V)),
                require(!#select(dy_nonzero,dy_poly_sub(W,V)),"undecided tangent sign");
                T=apply(dy_neg,T);
            ,
                require(#select(dy_nonzero,dy_poly_sub(W,V)),"undecided tangent sign");
            );
            return([A,dy_rem(T,A)]);
        );
        require(dy_add(sign,dy_ball(1))[3]>dy_e,"insufficient tangent-sign precision");
    );
    error("could not certify a half on the dyadic model");
};

dy_subtract_point(D,P,model) = {
    my([U,V] = D, [t,y0] = P);
    my(slope = dy_div(dy_sub(dy_neg(y0),dy_eval(V,t)),dy_eval(U,t)));
    my(T = dy_poly_add(V,dy_poly_scale(U,slope)));
    my(composed = dy_poly_mul(U,[dy_neg(t),dy_ball(1)]));
    if(#composed==3,return([composed,T]));
    require(#composed==4,"unexpected Mumford degree");
    my(quotient = dy_divrem(dy_poly_sub(model,dy_poly_mul(T,T)),composed)[1]);
    [quotient,apply(dy_neg,dy_rem(T,quotient))];
};

dy_embed_polynomial(A,root) = {
    vector(if(A==0,1,poldegree(A)+1),i,
        my(c=polcoef(A,i-1));
        dy_eval(vector(if(c==0,1,poldegree(lift(c),y)+1),j,dy_ball(polcoef(lift(c),j-1,y))),root);
    );
};

dy_degree_twelve_roots(f,data) = {
    my(z='z);
    dy_field=nfinit(z^12-6*z^11+27*z^10-88*z^9+222*z^8-402*z^7+563*z^6-756*z^5+714*z^4-554*z^3+519*z^2-120*z+157);
    my(primes=idealprimedec(dy_field,2));
    require(#primes==1 && primes[1].e==6 && primes[1].f==2,"wrong dyadic splitting field");
    dy_place=primes[1]; dy_e=dy_place.e;
    dy_pi=nfbasistoalg(dy_field,idealappr(dy_field,Mat([dy_place,1])));
    require(dy_v(dy_pi)==1,"wrong dyadic uniformizer");
    dy_units=idealstar(dy_field,Mat([dy_place,2*dy_e+1]),2);
    my(seeds=apply(row->Mod(Polrev(row,z),dy_field.pol),data), dF=deriv(f,x));
    for(i=1,#seeds,
        my(v=dy_v(subst(f,x,seeds[i])),d=dy_v(subst(dF,x,seeds[i])));
        require(v>2*d && v-d>=60,"incorrect dyadic root seed");
        for(j=1,i-1,
            require(dy_v(seeds[i]-seeds[j])<60,"overlapping dyadic root disks");
        );
    );
    apply(seed->dy_refine_degree_twelve_root(seed,f,dF),seeds);
};

dy_refine_degree_twelve_root(seed,f,dF) = {
    my(r=seed);
    while(dy_v(subst(f,x,r))<375,
        r=dy_mod(r-subst(f,x,r)/subst(dF,x,r),80);
    );
    my(v=dy_v(subst(f,x,r)),d=dy_v(subst(dF,x,r)));
    require(v>2*d && v-d>=60 && dy_v(seed-r)>=60,"root left its certified disk");
    dy_ball(r,v-d);
};

dy_kummer_class(U,roots) = {
    my(sign=dy_ball((-1)^(#U-1)));
    Mod(concat(apply(t->dy_bits(dy_mul(sign,dy_eval(U,t))),roots))~,2);
};

dy_collision_classes_2(f, data, basis, parities, branch) = {
    my(chart=(subst(f,x,2+4*x)-16)/128);
    require(denominator(Vec(chart))==1,"wrong dyadic chart");
    my(t_roots=dy_degree_twelve_roots(f,data), root=t_roots[1]);
    my(leading=dy_eval(dy_from_poly(deriv(f,x)),root));
    my(model=concat(vector(5,i,
        my(j=7-i);
        dy_mul(dy_eval(dy_from_poly(derivn(f,j,x)/j!),root),dy_pow(leading,j-2));
    ),[dy_ball(1)]));
    my(roots=vector(5,i,dy_div(leading,dy_sub(t_roots[i+1],root))));
    my(lagrange=vector(5,i,dy_lagrange(roots,i)));
    my(derivative=vector(5,i,dy_mul(dy_ball(i),model[i+1])));
    my(torsion=Mod(Mat(vector(4,i,concat(vector(5,j,
        dy_bits(if(i==j,dy_eval(derivative,roots[i]),dy_sub(roots[i],roots[j])))
    ))~)),2));
    my(proj=matker(torsion~)~);
    my([gK,base,gens]=basis);
    my(image=proj*Mat(apply(D->dy_kummer_class(dy_embed_polynomial(D[1],root),roots),gens)));
    my(higher=vector(2^#gens,j,jac_coefficient_bits(j-1,#gens)));
    my(divisors=apply(c->apply(A->dy_embed_polynomial(A,root),jac_parity_sum(gK,base,gens,c)),parities));
    my(classes=List());
    for(u=0,15,
        my(t=dy_ball(2+4*(16+u)));
        my(z=dy_sqrt(dy_eval(dy_from_poly(f),t)));
        if(dy_sub(z,dy_ball(branch))[3]<4*dy_e,z=dy_neg(z));
        require(dy_sub(z,dy_ball(branch))[3]>=4*dy_e,"wrong sign branch");
        my(tr=dy_sub(t,root));
        my(point=[dy_div(leading,tr),dy_div(dy_mul(dy_pow(leading,2),z),dy_pow(tr,3))]);
        for(j=1,#parities,
            my([U,V]=dy_subtract_point(divisors[j],point,model));
            require(#U==3,"unexpected Mumford degree in the dyadic check");
            if(vecsum(lift(dy_kummer_class(U,roots))),next);
            my(H=dy_half(U,V,model,roots,lagrange));
            my(target=proj*dy_kummer_class(H,roots));
            for(k=1,#higher,if(image*higher[k]~==target,listput(classes,parities[j]+2*higher[k])));
        );
    );
    Set(Vec(classes));
};
