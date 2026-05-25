function [GG] = elame2velame(n, GG)
    num_z = numel(GG.z);
    unitf = 1.0e8 * (365 * 24 * 3600);  % Convert [100mPa, s] to [Pa, yr]

    GG.mu = complex(zeros(n, num_z));
    GG.lamda = complex(zeros(n, num_z));

    % Expand GG.z to match the dimensions of GG.mum and GG.etam
    GG.z_expanded = repmat(GG.z, size(GG.mum, 1), 1);%
    
    % Vectorized computation of zfactor
    zfactor = GG.z_expanded ./ (GG.z_expanded + unitf * GG.mum ./ GG.etam);
    
    % Compute kk for each layer
    kk = GG.lamdam + 2 * GG.mum / 3;
    
    % Compute mu and lambda for each layer and each z
    GG.mu = zfactor .* GG.mum;
    GG.lamda = kk - 2 * GG.mu / 3;
end

