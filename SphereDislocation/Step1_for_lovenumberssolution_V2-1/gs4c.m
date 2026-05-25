function [bbb, kwji] = gs4c(aaa, bbb, exps)
    [n, ~, num_z] = size(bbb);  

    % Convert complex matrices to real matrices
    an_real = real(aaa);
    an_imag = imag(aaa);
    
    % 
    an_ext = cat(1, cat(2, an_real, -an_imag), cat(2, an_imag, an_real));

    bn_real = real(bbb);
    
    % 
    bn_ext = cat(1, bn_real, zeros(n, 1, num_z));

    % 
    [~, ~, num_z] = size(an_ext);
    kwji = zeros(1, num_z);  
    
    % 
    bn_result = zeros(size(bn_ext));
    
    % 
    for z = 1:num_z
        % 
        A_slice = an_ext(:, :, z);
        B_slice = bn_ext(:, :, z);
        
        % 
        [L, U, P] = lu(A_slice);
        Y = L \ (P * B_slice);
        B_slice = U \ Y;
    
        % 
        if any(abs(diag(U)) <= exps)
            kwji(z) = 1;
        end
        
        % 
        bn_result(:, :, z) = B_slice;
    end
    
    % 
    bn_ext = bn_result;
    
    % 
    bbb = complex(bn_ext(1:n,:,:), bn_ext(n+1:end,:,:));
end

