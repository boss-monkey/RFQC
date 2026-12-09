
 function cp = cal_capacity_p(rho,T)
    cv = cal_capacity(rho,T);
    dpdrho = EOS_PR_drho(rho,T);
    dpdT = EOS_PR_dT(rho,T);
    cp = cv + T./rho.^2 .*dpdT.^2./dpdrho;
 end