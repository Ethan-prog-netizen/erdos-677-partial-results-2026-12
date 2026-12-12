\\ Load after the genus-two rank and collision class verifiers.
default(recover, 0); \\ A failed check stops gp with exit status 1.

read("verify_677_genus2_arithmetic.gp");
read("verify_677_genus2_reciprocal_3.gp");

ratio_twelve_basis(f) = {
    my(entry=certificates[5]);
    require(entry[1..2]==[1,12] && #entry[5]==5,"wrong ratio-twelve rank certificate");
    jac_collision_basis(f,entry);
};

ratio_twelve_parities() = jac_parities([8,17],6);

{twelve_sextic=25*(x^3-12)^2-16*(x^5-12)*(x-12);
for(p=2,3,
    my(period=if(p==2,4,3));
    for(X=0,period-1,for(Y=0,period-1,
        if(!compatible_defects(1,12,p,X,Y),next);
        require(if(p==2,X%2 && Y==2,X==0 && Y),"wrong ratio-twelve defect residues");
    ));
);
twelve_classes_at_3=jac_reciprocal_classes_3(twelve_sextic,ratio_twelve_basis(twelve_sextic),ratio_twelve_parities());
require(#twelve_classes_at_3==64,"unexpected 3-adic restriction");
print("Ratio twelve at 3: 64 modulo-four coefficient classes remain.");}
