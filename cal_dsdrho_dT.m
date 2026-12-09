 function [dsdrho_T,dsdT_rho] = cal_dsdrho_dT(rho,T)
Cv = cal_capacity(rho,T);
dpdT = EOS_PR_dT(rho,T);
dsdrho_T = -dpdT./rho.^2;
dsdT_rho = Cv./T;
 end