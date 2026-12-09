function [ W ] = U_to_W(U)
rho = U(1,:);
u = U(2,:)./ U(1,:);
E = U(3,:);
alphaS =  U(4,:);
E0S =  U(5,:);

p =1./alphaS.*(E - E0S - 0.5*rho.*u.^2);

W  = [rho; u; p;alphaS;E0S];
end