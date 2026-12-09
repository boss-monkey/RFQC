function F_U = cal_flux(W, N)

    % W_L = [W(:,1), W(:,1:N)]; 
    % W_R = [W(:,1:N), W(:,N)];
   [W_L, W_R] = cal_Reconstruct_MUSCL_minmod(W,N);
    [Flux3, g_flux, u_interface] = Numerical_flux_HLLC_Consistent(W_L, W_R);

    F_U = zeros(5, N);
    F_U(1:3, :) = Flux3(:, 2:N+1) - Flux3(:, 1:N);
    
    Phi_i = W(4:5, :); 
    diff_g = g_flux(:, 2:N+1) - g_flux(:, 1:N);
    diff_u = u_interface(2:N+1) - u_interface(1:N);
    F_U(4:5, :) = diff_g - Phi_i .* [diff_u; diff_u];
   
end