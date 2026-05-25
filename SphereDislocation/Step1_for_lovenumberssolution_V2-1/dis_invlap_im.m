function tlove = dis_invlap_im(base_folder, t0, n, GG, ndepth, depth, deform)
    dm = ndepth * 32;
    a = 4.0;
    ns = 20;
    nd = 19;
    
    % Compute alfa and beta
    loop_values = 0:(ns+nd);  % Vector for loop values
    alfa = complex(a, (loop_values + 0.5) * pi);
    signb_vector = (-1).^loop_values;  % Vector of alternating signs
    beta = exp(a) * signb_vector;
    
    % Compute bdif and adjust beta accordingly
    temp1 = cumprod((nd+1:-1:2) ./ (1:nd));  % Compute all products in one line
    bdif0 = temp1 .* (1:nd) / ((nd+1) * 1.0);
    bdif0 = bdif0 / (2^nd);  % Divide each element by 2^nd
    
    bdif1 = cumsum(bdif0);  % Cumulative sum of bdif0
    bdif = fliplr(bdif1);   % Reverse the order of bdif1
    
    % Adjust beta values for indices ns+2 to ns+1+nd
    beta(ns+2:ns+1+nd) = beta(ns+2:ns+1+nd) .* bdif;
    
    % Compute all z0 values
    z0 = alfa / t0;
    %  z0 
    z0 = flip(z0);
    beta = flip(beta);
    
    % Update GG structure for vectorized input
    % Assuming GG is a struct and GG.z needs to be a vector
    GG.z = z0;
    num_z = numel(GG.z);
    
    % Call loven function with vectorized inputs
    % Assumes loven has been modified to handle vector inputs and outputs multi-dimensional matrix
    love = loven(base_folder, n, GG, ndepth, depth, deform);
    
    % Reshape and scale loves
    % Assumes loves is returned with an additional dimension for each z0
    love = reshape(love, [dm, num_z]);
    yh = love ./ z0;
    
    %  beta_scaled
    beta_scaled = beta / t0;  % 1x40
    
    % 
    ft0 = sum(beta_scaled .* imag(yh), 2);  % 640x1
    
    % Final adjustments to ft0 and reshape
    ft0 = -ft0;
    tlove = reshape(ft0, [ndepth, 4, 8]);

end
