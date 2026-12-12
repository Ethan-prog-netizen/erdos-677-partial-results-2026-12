\\ Exact height calculations for the Cassels–Flynn Kummer coordinates.
\\ The specialized defining and duplication forms are supplied by each verifier.
default(recover, 0); \\ A failed check stops gp with exit status 1.

kummer_exponents(degree) = {
    my(exponents=List());
    for(i=0,degree,for(j=0,degree-i,for(k=0,degree-i-j,
        listput(exponents,[i,j,k,degree-i-j-k]);
    )));
    Vec(exponents);
};

kummer_monomial(e) = k1^e[1]*k2^e[2]*k3^e[3]*k4^e[4];
kummer_coefficient(P,e) =
    polcoef(polcoef(polcoef(polcoef(P,e[1],k1),e[2],k2),e[3],k3),e[4],k4);

kummer_height_difference(forms, upper_bits, lower_bits) = {
    my(exponents=kummer_exponents(8), degree_four=kummer_exponents(4));
    my(monomials=apply(kummer_monomial,degree_four));
    my(products=concat(apply(P->apply(m->P*m,monomials),forms)));
    my(A=Mat(apply(P->apply(e->kummer_coefficient(P,e),exponents)~,products)));
    my(B=Mat(vector(4,i,apply(e->kummer_coefficient([k1,k2,k3,k4][i]^8,e),exponents)~)));
    my(weights=matinverseimage(A,B));
    require(#weights==4,"missing homogeneous identities");
    my(d=denominator(weights),C=d*weights);
    require(A*C==d*B,"invalid homogeneous identities");
    my(lower=vecmax(vector(4,i,vecsum(abs(C[#monomials+1..#products,i])))));
    my(upper=vecmax(apply(P->vecsum(abs(apply(e->kummer_coefficient(P,e),degree_four))),forms[2..5])));
    require(upper<2^upper_bits && lower<2^lower_bits,"unexpected height difference bounds");
};

kummer_polarized_f(f,s,p) = {
    my(c=vector(7,i,polcoef(f,i-1,x)));
    2*c[1]+c[2]*s+2*c[3]*p+c[4]*s*p+2*c[5]*p^2+c[6]*s*p^2+2*c[7]*p^3;
};

kummer_flynn_square_rows(pair) = {
    my(a='aa,c='cc,degree=25);
    vector(2*(degree+1)^2,i,
        my(j=(i-1)%(degree+1)^2);
        polcoef(polcoef(pair[1+(i-1)\(degree+1)^2],j\(degree+1),a),j%(degree+1),c)
    )~;
};

kummer_check_flynn_coordinates(f,multiplier,square_bits,linear_bits) = {
    my(a='aa,c='cc,k='kk,s=a+c,p=a*c,disc=(a-c)^2);
    my(fa=subst(f,x,a),fc=subst(f,x,c),F=kummer_polarized_f(f,s,p));
    my(W=(F^2-4*fa*fc)/disc);
    require(type(W)=="t_POL","expected exact Kummer numerator division");
    my([f1,f3,f4,f5,f6]=apply(i->polcoef(f,i,x),[1,3,4,5,6]));

    \\ Reduce disc^3 times each k^j using disc*k^2=2*F*k-W.
    my(red=[[disc^3,0],[0,disc^3],[0,0],[0,0],[0,0]]);
    for(j=3,5,red[j]=[-W*red[j-1][2]/disc,red[j-1][1]+2*F*red[j-1][2]/disc]);
    my(columns=apply(e->s^e[1]*p^e[2]*red[e[3]+1],kummer_exponents(4)));
    my(odd=[k*c-2*f6*p*c^3-f5*p*c^2,
        k-(f3+f5*p)*c-2*f4*c^2-(2*f5+2*f6*s)*c^3,c^3,c^2,c,1]);
    my(targets=apply(R->my(T=substvec(R,[a,c],[c,a]),N=R^2*fa+T^2*fc-R*T*(F-disc*k));
        require(poldegree(N,k)<=3,"unexpected degree in the square numerator");
        sum(j=0,3,polcoef(N,j,k)*red[j+1])/disc
    ,odd));

    my(A=Mat(apply(kummer_flynn_square_rows,columns)));
    my(C=matinverseimage(A,Mat(apply(kummer_flynn_square_rows,targets))));
    require(#C==6,"missing Flynn coordinate squares");
    for(i=1,#C,require(columns*C[,i]==targets[i],"invalid Flynn square identity"));
    require(multiplier%denominator(C)==0 &&
        vecmax(apply(v->vecsum(abs(multiplier*v)),Vec(C)))<2^square_bits,
        "unexpected coefficient lengths for the odd squares");
    my(even_sum=1+vecsum(abs([f1,f3,f5])));
    require(multiplier%4==0 && multiplier*max(25,even_sum^2/4)<2^square_bits
        && max(5,even_sum+1)<2^linear_bits,"unexpected even-coordinate coefficient bounds");
};

kummer_check_integral_cusp(f,ratio,bits) =
    kummer_check_rational_ratio_cusp(f,1,ratio,2,bits);

kummer_check_rational_ratio_cusp(f,a,b,root_bound,bits) = {
    require(a^4*b<root_bound^5,"invalid bound for the integral cusp parameter");
    my(alpha=Mod(x,x^5-a^4*b)/a,value=subst(f,x,alpha),z=5*(a*alpha^3-b));
    require(value==z^2 && z!=0,"invalid cusp");
    my(correction=sum(i=2,6,[1,2,4,6,9][i-1]*polcoef(f,i,x)*alpha^(i-2)));
    my(K=a^10*[4*value,8*alpha*value,4*alpha^2*value,subst(deriv(f,x),x,alpha)^2-4*value*correction]);
    my(bounds=apply(v->vecsum(abs(Vec(subst(lift(v),x,root_bound*x)))),K));
    require(denominator(K)==1 && vecmax(bounds)<2^bits,"unexpected Kummer height bound for cusp");
};

kummer_finite_pair(f,r,l,D) = {
    my([U,V]=D);
    require(poldegree(U)==2 && polcoef(U,0)!=0,"expected two finite original abscissae");
    my(u=Mod(x,U),T=r+l/u,Z=l*V/u^3);
    my(s=trace(T),p=norm(T),separation=s^2-4*p);
    require(separation!=0,"expected distinct original abscissae");
    my(coordinates=apply(lift,[1,s,p,(kummer_polarized_f(f,s,p)-2*norm(Z))/separation]));
    require(#select(v->poldegree(v,y)>0,coordinates)==0,"nonrational Kummer coordinates");
    apply(v->polcoef(v,0,y),coordinates);
};

kummer_primitive(coordinates) = {
    my(integers=denominator(coordinates)*coordinates);
    integers/content(integers);
};

kummer_height_interval(forms,point,iterations,lower_error,upper_error) = {
    my(delta=forms[2..5],variables=[k1,k2,k3,k4],K=kummer_primitive(point));
    require(substvec(forms[1],variables,K)==0,"point is off the Kummer surface");
    for(i=1,iterations,K=kummer_primitive(substvec(delta,variables,K)));
    my(e=logint(vecmax(abs(K)),2));
    [(e-lower_error)/4^iterations,(e+1+upper_error)/4^iterations];
};

kummer_divisor_height_interval(f,forms,g,r,l,D,iterations,lower_error,upper_error) = {
    for(m=0,3,
        my(U=D[1]);
        if(D==[1,0],return([0,0]));
        if(poldegree(U)==2 && polcoef(U,0)!=0 && poldisc(U)!=0,
            return(kummer_height_interval(forms,kummer_finite_pair(f,r,l,D),
                iterations,lower_error,upper_error)/4^m));
        D=jac_mul(g,D,2);
    );
    error("could not obtain a finite Kummer pair");
};

kummer_check_period_disks(f,centers,radius,gap,root_radius,imag_weight=1) = {
    require(#centers==6 && poldegree(f)==6,"expected a sextic with six root disks");
    my(projection=apply(z->real(z)+imag_weight*imag(z),centers));
    for(i=1,#centers,
        my(z=centers[i],coefficients=vector(7,j,subst(derivn(f,j-1,x),x,z)/(j-1)!));
        my(bounds=apply(c->abs(real(c))+abs(imag(c)),coefficients));
        my(linear=vecmax(abs([real(coefficients[2]),imag(coefficients[2])]))*radius);
        require(bounds[1]+sum(j=3,7,bounds[j]*radius^(j-1))<linear,"uncertified root disk");
        require(real(z)^2+imag(z)^2<(root_radius-radius)^2,"root disk lies outside the radius bound");
    );
    require(vecmin(vector(5,i,projection[i+1]-projection[i]))>gap+2*(1+abs(imag_weight))*radius,
        "root disk projections are too close");
};
