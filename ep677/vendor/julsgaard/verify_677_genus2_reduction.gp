\\ Good-reduction sieve on integral-center lifts of the genus-two models.
default(recover, 0); \\ A failed check stops gp with exit status 1.

ff_sieve_key(D,one,d) = { vector(5,i,
    my(c=one*if(i<=3,polcoef(D[1],i-1),polcoef(D[2],i-4)));
    vector(d,j,polcoef(c.pol,j-1));
); };
ff_sieve_group(g,gens,N,one,d) = {
    my(id=[1,0],members=[id], keys=[ff_sieve_key(id,one,d)]);
    for(i=1,#gens,
        my(P=gens[i]);
        if(setsearch(keys,ff_sieve_key(P,one,d)),next);
        require(jac_mul(g,P,N)==id,"projected generator order is incompatible with group order");
        my(H=List(members),Q=P);
        while(!setsearch(keys,ff_sieve_key(Q,one,d)),
            for(j=1,#members,listput(H,jac_add(g,Q,members[j])));
            Q=jac_add(g,Q,P);
            require(#H<=N,"subgroup order exceeded known order");
        );
        members=Vec(H);
        keys=Set(apply(D->ff_sieve_key(D,one,d),members));
        require(#keys==#members,"noncanonical group key");
        if(#members==N,break);
    );
    members;
};
ff_sieve_integral_images(g,p,r,l,one,a,b,odd) = {
    my(neg=[x,-3*a*l^2], L=List([[1,0],jac_mul(g,jac_add(g,neg,neg),odd)]));
    for(i=0,p-1,
        my(t=Mod(i,p),A=a*t^5-b,B=5*(a*t^3-b),C=4*(a*t-b),z);
        require(A||B,"exceptional good prime in the lifting equation");
        my(squares=if(A==0,[C/B],if(issquare(B^2-4*A*C,&z),[(B+z)/(2*A),(B-z)/(2*A)],[])));
        for(j=1,#squares,
            my(U=squares[j]);
            if(!issquare(U),next);
            my(D=jac_point_odd(one*i,one*lift(2*A*U-B),r,l));
            listput(L,jac_mul(g,jac_add(g,D,neg),odd));
        );
    );
    Vec(L);
};
ff_sieve_basis(f,g,p,r,l,one,a,ts,odd) = {
    my(neg=[x,-3*a*l^2]);
    my(G=apply(t->my(z,D);
        require(issquare(subst(f,x,t),&z),"basis point failed");
        z=abs(z);
        if(valuation(t,p)<0,
            D=[x,one*lift(Mod(z/t^3,p))*l^2],
            D=jac_point_odd(one*lift(Mod(t,p)),one*lift(Mod(z,p)),r,l)
        );
        jac_mul(g,jac_add(g,D,neg),odd),ts));
    concat(G,[jac_mul(g,jac_add(g,neg,neg),odd)]);
};
ff_sieve_cosets(g,gens,modulus,order,one,d) = {
    my(group=ff_sieve_group(g,gens,order,one,d));
    my(kernel=ff_sieve_group(g,apply(D->jac_mul(g,D,modulus),gens),order,one,d));
    my(cosets=Map(),representatives=List());
    for(i=1,#group,
        my(P=group[i]);
        if(mapisdefined(cosets,ff_sieve_key(P,one,d)),next);
        listput(representatives,P);
        for(j=1,#kernel,
            mapput(cosets,ff_sieve_key(jac_add(g,P,kernel[j]),one,d),#representatives);
        );
    );
    require(#representatives*#kernel==#group && mapget(cosets,ff_sieve_key([1,0],one,d))==1,
        "invalid coset enumeration");
    my(transitions=apply(P->my(multiples=vector(modulus,j,jac_mul(g,P,j-1)));
        matrix(#representatives,modulus,i,j,
            mapget(cosets,ff_sieve_key(jac_add(g,representatives[i],multiples[j]),one,d))),gens));
    [cosets,#representatives,transitions];
};

ff_sieve_coefficient_coset(transitions,coefficients,coset=1) = {
    for(i=1,#coefficients,coset=transitions[i][coset,coefficients[i]+1]);
    coset;
};

ff_sieve_count_points(f,p,d) = {
    my(field=ffgen(ffinit(p,d,'w)),count=2);
    \\ Every curve chart here has two rational points at infinity.
    for(i=0,p-1,for(j=0,if(d==1,0,p-1),
        my(value=subst(f,x,i+j*field));
        count+=if(value==0,1,2*issquare(value));
    ));
    count;
};

ff_sieve_center_control(g,p,r,l,one,a,b,odd,centers) = {
    my(X=centers[1],Y=centers[2]);
    require(X%p && a*Y*(Y^2-1)*(Y^2-4)==b*X*(X^2-1)*(X^2-4),
        "expected a finite integral center control");
    my(t=Mod(Y/X,p), z=2*(a*t^5-b)*X^2-5*(a*t^3-b));
    my(P=jac_point_odd(one*lift(t),one*lift(z),r,l), neg=[x,-3*a*l^2]);
    jac_mul(g,jac_add(g,P,neg),odd);
};

jac_double_coefficient_modulus(classes,modulus,rank) = {
    my(higher=vector(2^rank,j,jac_coefficient_bits(j-1,rank)));
    concat(apply(c->apply(h->c+modulus*h,higher),classes));
};

jac_lifts_mod_eight(classes,rank) = jac_double_coefficient_modulus(classes,4,rank);

ff_sieve_certified_order(f,p) = {
    require(p>5 && poldisc(f)%p && pollead(f)%p,"expected good reduction");
    my(N=subst(hyperellcharpoly(Mod(1,p)*f),x,1));
    my(C1=ff_sieve_count_points(f,p,1),C2=ff_sieve_count_points(f,p,2));
    require(N==(C1^2+C2)/2-p,"inconsistent Jacobian order");
    N;
};

ff_sieve_model(f,p) = {
    my(d=vecmin(apply(poldegree,Vec(factormod(f,p)[,1]))));
    my(field=ffgen(ffinit(p,d,'w)),one=field^0,r=polrootsmod(f,field)[1]);
    my([g,l]=jac_monic_model(f,r));
    [g,r,l,one,d];
};

ff_sieve_index_row(f,a,ts,q,p) = {
    my(N=ff_sieve_certified_order(f,p),[g,r,l,one,d]=ff_sieve_model(f,p));
    require(N%q==0,"the index test needs a factor of q in the Jacobian order");
    my(G=ff_sieve_basis(f,g,p,r,l,one,a,ts,N/q), i=1);
    while(i<=#G && G[i]==[1,0],i++);
    require(i<=#G,"the projected generators all vanished");
    my(multiples=vector(q,j,jac_mul(g,G[i],j-1)));
    require(#Set(multiples)==q && jac_mul(g,G[i],q)==[1,0],"expected a cyclic image of order q");
    apply(D->my(indices=select(Q->Q==D,multiples,1));
        require(#indices==1,"a generator lies outside the cyclic image");
        indices[1]-1,G);
};

ff_sieve_integral_cosets(f,a,b,ts,modulus,p,controls=[]) = {
    my(N=ff_sieve_certified_order(f,p),S=2^valuation(N,2),odd=N/S);
    my([g,r,l,one,d]=ff_sieve_model(f,p));
    my(G=ff_sieve_basis(f,g,p,r,l,one,a,ts,odd));
    my([cosets,count,transitions]=ff_sieve_cosets(g,G,modulus,S,one,d));
    my(allow=ff_sieve_integral_images(g,p,r,l,one,a,b,odd));
    my(allowed=vector(count));
    for(i=1,#allow,
        my(coset);
        if(mapisdefined(cosets,ff_sieve_key(allow[i],one,d),&coset),allowed[coset]=1);
    );
    my(control_cosets=apply(C->
        my(P=ff_sieve_center_control(g,p,r,l,one,a,b,odd,C),coset);
        require(mapisdefined(cosets,ff_sieve_key(P,one,d),&coset),"integral center control missed the subgroup");
        coset,controls));
    [transitions,allowed,control_cosets];
};

jac_integral_class_sieve(f,a,b,ts,classes,modulus,p,controls=[]) = {
    my([transitions,allowed,control_cosets]=ff_sieve_integral_cosets(f,a,b,ts,modulus,p,controls));
    my(kept=select(c->allowed[ff_sieve_coefficient_coset(transitions,c)],classes));
    if(#control_cosets,
        my(represented=Set(apply(c->ff_sieve_coefficient_coset(transitions,c),kept)));
        for(i=1,#control_cosets,
            require(setsearch(represented,control_cosets[i]),
                "integral center control missed the surviving cosets");
        );
    );
    kept;
};
