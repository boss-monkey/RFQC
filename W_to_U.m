
function [ U ] = W_to_U(W)

rho = W(1,:);
u   = W(2,:);
p   = W(3,:);
alphaS   = W(4,:);
E0S   = W(5,:);
e =E0S./rho  + p./rho.*alphaS;

U  = [rho; rho.*u; rho.*e+rho.*(u.^2) /2;alphaS; E0S];
end