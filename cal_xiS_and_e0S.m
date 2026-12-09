
function [ xiS,E0S,gammaS, Pi ] = cal_xiS_and_e0S(c,e,T,p,rho)

h = e+p./rho;
gammaS = 1+c.^2./h;

xiS = 1./(gammaS-1);
E0S = e.*rho - p.*xiS;
Pi = E0S./xiS./gammaS;
end