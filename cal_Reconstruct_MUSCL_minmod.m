function [W_L, W_R] = cal_Reconstruct_MUSCL_minmod(W, N)

    W_padded = [W(:, 1), W(:, 1), W, W(:, N), W(:, N)];

    W_im1 = W_padded(:, 1:N+2);
    W_i   = W_padded(:, 2:N+3);
    W_ip1 = W_padded(:, 3:N+4);

    DeltaF = W_ip1 - W_i;
    DeltaB = W_i - W_im1; 

    s = zeros(size(DeltaF)); 
    
    prod = DeltaF .* DeltaB;
    mask = (prod > 0);
    s(mask) = sign(DeltaF(mask)) .* min(abs(DeltaF(mask)), abs(DeltaB(mask)));
    

    W_left_cells = W_padded(:, 2:N+2); 
    s_left_slopes = s(:, 1:N+1);
    W_L = W_left_cells + 0.5 * s_left_slopes;

    W_right_cells = W_padded(:, 3:N+3);
    s_right_slopes = s(:, 2:N+2);
    W_R = W_right_cells - 0.5 * s_right_slopes;

end
