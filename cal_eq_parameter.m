 function [c_mix,e_mix,s_mix,T,alpha,beta]= cal_eq_parameter(p,rho)

     [~,pc,~,~,M] = cal_critical_parameter();
     N = length(p);
     V = M./rho;
     T =  cal_T_EOS_PR(p,rho);
     c_mix = cal_c_rho_T(rho,T);
     e_mix = cal_energy(rho,T);
     s_mix = cal_entropy(rho,T);
     alpha = zeros(size(rho));
     beta = zeros(size(rho)); 
     for i = 1:N
         if p(i) < pc*0.999
             [Tsat,rho_v,rho_l,V_v, V_l] = cal_T_saturation(p(i));
              if rho(i) > rho_v && rho(i)<rho_l
                 alpha(i) = (rho(i)-rho_l)/(rho_v-rho_l);

                 beta(i) = (V(i)-V_l)/(V_v-V_l);
                 T(i) = Tsat;

                 e_l = cal_energy(rho_l,Tsat);
                 e_v = cal_energy(rho_v,Tsat);
                 e_mix(i) =  beta(i)*e_v + (1- beta(i))*e_l; 


                 s_l = cal_entropy(rho_l,Tsat);
                 s_v = cal_entropy(rho_v,Tsat);
                 s_mix(i) =  beta(i)*s_v + (1- beta(i))*s_l; 

                 h_l = e_l + p(i)./rho_l;
                 h_v = e_v + p(i)./rho_v;
                 dTdP = Tsat.*(1./rho_v - 1./rho_l)./(h_v-h_l);
                 dpdT_l = EOS_PR_dT(rho_l,Tsat);
                 dpdT_v = EOS_PR_dT(rho_v,Tsat);
                 dpdrho_l = EOS_PR_drho(rho_l,Tsat);
                 dpdrho_v = EOS_PR_drho(rho_v,Tsat);
                 drholdP = (1- dpdT_l*dTdP)/dpdrho_l;
                 drhovdP = (1- dpdT_v*dTdP)/dpdrho_v;

                 cp_l =  cal_capacity_p(rho_l,Tsat);
                 cp_v =  cal_capacity_p(rho_v,Tsat);

                 [dsdrho_T_l,dsdT_rho_l] = cal_dsdrho_dT(rho_l,Tsat);
                 [dsdrho_T_v,dsdT_rho_v] = cal_dsdrho_dT(rho_v,Tsat);

                 dsdP_l = dsdrho_T_l.*drholdP +dsdT_rho_l.*dTdP;
                 dsdP_v = dsdrho_T_v.*drhovdP +dsdT_rho_v.*dTdP;
                 cs = Tsat.*(alpha(i)*rho_v/cp_v*dsdP_v^2 + (1-alpha(i))*rho_l/cp_l*dsdP_l^2);

                 c_l = cal_c_rho_T(rho_l,Tsat);
                 c_v = cal_c_rho_T(rho_v,Tsat);

                 c_mix(i) = (rho(i)*((alpha(i)/rho_v/c_v^2 + (1-alpha(i))/rho_l/c_l^2) +cs))^(-0.5); 
              elseif rho(i) < rho_v
                   alpha(i) = 1;
                   beta(i) = 1;
             end
         end

     end
end
