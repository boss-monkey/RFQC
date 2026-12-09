%% Solving for saturation temperature

function [Tsat, rho_v, rho_l, V_v, V_l] = cal_T_saturation(P)
    Ru = 8.31443;
    T = cal_T_guess(P);
    iter = 0;
    max_iter = 50;
    converged = false;
    
    while ~converged && iter < max_iter
        [a, b, ~, dadT] = cal_PR(T);

        A = a * P / (Ru^2 * T.^2);
        B = b * P / (Ru * T);
        
        coeffs = [1, -(1 - B), (A - 2*B - 3*B.^2), -(A*B - B.^2 - B.^3)];
        Z_roots = roots(coeffs);
        
        Z_real = real(Z_roots(abs(imag(Z_roots)) < 1e-6));
        Z_real = sort(Z_real);

        if length(Z_real) < 2 || (Z_real(end) - Z_real(1)) < 1e-4
            T = T * 0.95; 
            iter = iter + 1;
            continue;
        end
        
        Z_l = Z_real(1);
        Z_v = Z_real(end);

        lnphiv = cal_lnphi(A, B, Z_v);
        lnphil = cal_lnphi(A, B, Z_l);
        W = lnphiv - lnphil;

        if abs(W) < 1e-10
            converged = true;
            break;
        end

        dlnphiv_dT = cal_dlnphidT(A, B, Z_v, a, dadT, T);
        dlnphil_dT = cal_dlnphidT(A, B, Z_l, a, dadT, T);
        dWdT = dlnphiv_dT - dlnphil_dT;

        if abs(dWdT) < 1e-12
            dWdT = sign(dWdT + eps) * 1e-12;
        end
        
        dT = -W / dWdT;

        max_dT = 0.10 * T;
        if abs(dT) > max_dT
            dT = sign(dT) * max_dT;
        end

        alpha = 1.0;
        T_new = T + alpha * dT;
        
        for ls = 1:5 
            if T_new > 0
                [a_tr, b_tr, ~, ~] = cal_PR(T_new);
                A_tr = a_tr * P / (Ru^2 * T_new^2);
                B_tr = b_tr * P / (Ru * T_new);
                c_tr = [1, -(1 - B_tr), (A_tr - 2*B_tr - 3*B_tr^2), -(A_tr*B_tr - B_tr^2 - B_tr^3)];
                r_tr = roots(c_tr);
                Zr_tr = sort(real(r_tr(abs(imag(r_tr)) < 1e-6)));
                
                if length(Zr_tr) >= 2 && (Zr_tr(end) - Zr_tr(1)) > 1e-4
                    W_tr = cal_lnphi(A_tr, B_tr, Zr_tr(end)) - cal_lnphi(A_tr, B_tr, Zr_tr(1));
                    if abs(W_tr) < abs(W)
                        break; 
                    end
                end
            end
            alpha = alpha * 0.5; 
            T_new = T + alpha * dT;
        end
        
        if abs(T_new - T) < 1e-6 * T && abs(W) < 1e-8
            converged = true;
        end
        T = T_new;
        iter = iter + 1;
    end

    [a, b, M, ~] = cal_PR(T);
    A = a * P / (Ru^2 * T^2);
    B = b * P / (Ru * T);
    c_final = [1, -(1 - B), (A - 2*B - 3*B^2), -(A*B - B^2 - B^3)];
    r_final = roots(c_final);
    Z_final = sort(real(r_final(abs(imag(r_final)) < 1e-6)));
    
    Z_l = Z_final(1);
    Z_v = Z_final(end);
    V_l = Z_l * Ru * T / P;
    V_v = Z_v * Ru * T / P;
    rho_l = M ./ V_l;
    rho_v = M ./ V_v;
    Tsat = T;
end

function T0 = cal_T_guess(P)
[Tc,Pc,~,omega] = cal_critical_parameter();

    Pr = P/ Pc;
    k = 5.3727 * (1 + omega);
    discriminant = k^2 - 4 * k * log(Pr);
    Tr_guess = 2 * k ./ (k + discriminant.^0.5);

    T0 = Tr_guess * Tc;
end

function lnphi = cal_lnphi(A,B,Z)
        sqrt2 = sqrt(2);
        E =  (Z + (1 + sqrt2).*B)./(Z + (1 - sqrt2).*B);
        lnphi = (Z - 1) - log(Z - B) - A./(2*sqrt2.*B).*log(E);
end

function dlnphidT = cal_dlnphidT(A,B,Z,a,dadT,T)
    sqrt2 = 2^0.5;
    dAdT = A./a.*dadT - 2*A./T;
    dBdT = -B./T;
    dABdT = dAdT./B - dBdT.*A./B.^2;
    [ dFdZ,dFdA,dFdB ] = cal_Factor(A,B,Z);

    dZdT = -(dFdA.*dAdT+dFdB.*dBdT)./dFdZ;

    dlnEdT = 2*sqrt2*(Z.*dBdT - B.*(dZdT))./...
          ((Z+(1+sqrt2).*B).*(Z+(1-sqrt2).*B)); 
    E =  (Z + (1 + sqrt2).*B)./(Z + (1 - sqrt2).*B);
    dlnphidT = dZdT - 1./(Z-B).*(dZdT -dBdT ) - 1/(2*sqrt2)*(dABdT.*log(E) + A./B.*dlnEdT);


end

function [ dF1,dF2,dF3 ] = cal_Factor(A,B,Z)

    dF1 = 3*Z.^2 -2*(1-B).*Z +(A-2*B-3*B.^2);
    dF2 = Z - B;
    dF3 = Z.^2 - 2*Z - 6*B.*Z -A +2.*B +3.*B.^2;     
    
end

