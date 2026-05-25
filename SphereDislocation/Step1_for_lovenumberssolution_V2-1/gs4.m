function [B, kwji] = gs4(A, B, ep)
    %
    [n, ~, num_z] = size(A);
    kwji = zeros(1, num_z);  % 
    
    % 
    B_result = zeros(size(B));

    for z = 1:num_z
        % 
        A_slice = A(:, :, z);
        B_slice = B(:, :, z);
        
        % 
        [L, U, P] = lu(A_slice);
        Y = L \ (P * B_slice);
        B_slice = U \ Y;

        % 
        if any(abs(diag(U)) <= ep)
            kwji(z) = 1;
        end
        
        % 
        B_result(:, :, z) = B_slice;
    end
    
    % 
    B = B_result;
end
