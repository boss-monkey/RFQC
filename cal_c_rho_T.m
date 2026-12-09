 function c = cal_c_rho_T(rho,T)

    Cv = cal_capacity(rho,T);
    dpdrho = EOS_PR_drho(rho,T);
    dpdT = EOS_PR_dT(rho,T);
    c = (dpdrho + T./Cv./rho.^2.*dpdT.^2).^0.5;


 end