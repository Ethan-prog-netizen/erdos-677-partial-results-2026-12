\\ Load after verify_677_ratio_three_local.gp. All local scalars carry a
\\ center, an absolute precision, and a lower bound on their valuation.
default(recover, 0); \\ A failed check stops gp with exit status 1.

read("verify_677_genus2_dyadic_arithmetic.gp");

{[dy_field,dy_place,seeds] = ratio_three_dyadic_seeds();
dy_e = dy_place.e;
dy_pi = nfbasistoalg(dy_field,idealappr(dy_field,Mat([dy_place,1])));
require(dy_v(dy_pi)==1,"wrong uniformizer");
dy_units = idealstar(dy_field,Mat([dy_place,5]),2);
require(#select(n->n%2,dy_units.cyc)==0,"unexpected odd unit-group factor");
scaled = genus2_model(1,3)[2];
scaled_roots = apply(seed -> dy_root(seed,scaled),seeds);
t_roots = apply(r -> dy_div(r,dy_ball(3)),scaled_roots);
f = 25*(x^3-3)^2-16*(x^5-3)*(x-3);
root = t_roots[1];
leading_ball = dy_eval(dy_from_poly(deriv(f,x)),root);
model = concat(vector(5,i,
    my(j=7-i); dy_mul(dy_eval(dy_from_poly(derivn(f,j,x)/j!),root),dy_pow(leading_ball,j-2));
),[dy_ball(1)]);
roots = vector(5,i,dy_div(leading_ball,dy_sub(t_roots[i+1],root)));
lagrange = vector(5,i,dy_lagrange(roots,i));
derivative_model = vector(5,i,dy_mul(dy_ball(i),model[i+1]));
torsion = Mod(Mat(vector(4,i,concat(vector(5,j,
    dy_bits(if(i==j,dy_eval(derivative_model,roots[i]),dy_sub(roots[i],roots[j])))
))~)),2);
annihilator = matker(torsion~)~;

root_K = Mod(y,scaled)/3;
leading_K = subst(deriv(f,x),x,root_K);
curve_K = x^5+Polrev(vector(5,i,
    my(j=7-i); subst(derivn(f,j,x)/j!,x,root_K)*leading_K^(j-2);
),x);
base_K = [x,3*leading_K^2];
negative_K = [x,-3*leading_K^2];
infinity_K = jac_add(curve_K,negative_K,negative_K);
t3 = certificates[2][5][3]/3;
require(issquare(subst(f,x,t3),&z3),"wrong rational point");
point_K = [x-leading_K/(t3-root_K),leading_K^2*z3/(t3-root_K)^3];
generator_K = jac_add(curve_K,point_K,negative_K);

checked = 0;
for(c=0,3,forstep(b=1,3,2,
    my(D = jac_add(curve_K,jac_mul(curve_K,generator_K,b),
        jac_mul(curve_K,infinity_K,c)));
    my(shifted = jac_add(curve_K,D,base_K));
    my(coordinates = apply(A -> dy_embed_polynomial(A,scaled_roots[1]),shifted));
    for(u=0,15,
        if(u%2==0 && u!=0 && u%8!=4,next);
        my(t = 3+32*u, z = sqrt(subst(f,x,t)+O(2^100)));
        if(lift(z+O(2^5))!=120%32,z=-z);
        require(lift(z+O(2^5))==120%32,"wrong sign branch");
        my(difference = dy_sub(dy_ball(t),root));
        my(P = [dy_div(leading_ball,difference),
            dy_div(dy_mul(dy_pow(leading_ball,2),dy_ball(lift(z),2*padicprec(z,2))),
                dy_pow(difference,3))]);
        my([U,V] = dy_subtract_point(coordinates,P,model));
        my(A = dy_half(U,V,model,roots,lagrange));
        my(image = Mod(concat(apply(t -> dy_bits(dy_eval(A,t)),roots))~,2));
        require(annihilator*image != 0*(annihilator*image),"a dyadic difference is four-divisible");
        checked++;
    );
));
require(checked==88,"incomplete disk and coefficient enumeration");
print("Verified 88 dyadic exclusions. Length-five disjoint collisions cannot have product ratio 3.");}
