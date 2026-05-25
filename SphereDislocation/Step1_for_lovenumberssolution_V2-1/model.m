function model(input_folder, course_folder, filemodel, GG, ihomo)
%% ========================================================================
%
%  input:
%      1 r_km
%      2 depth_km
%      3 rho_gcm3
%      4 lambda_GPa
%      5 muM_GPa
%      6 muK_GPa
%      7 etaM_Pas
%      8 etaK_Pas
%
%  output：
%      1 r_km
%      2 g
%      3 rho_gcm3
%      4 lambda = 10 * lambda_GPa
%      5 muM    = 10 * muM_GPa
%      6 muK    = 10 * muK_GPa
%      7 etaM_Pas
%      8 etaK_Pas
%
%  outputfile：
%      model1_incore.dat
%      model2_outcore.dat
%      model3_mantle.dat
%
%  rule：
%      m layer = 2m-1 -> 2m
%% ========================================================================

    if nargin < 5 || isempty(ihomo)
        ihomo = 1;
    end

    if ~isfield(GG, 'gnewtn') || isempty(GG.gnewtn)
        GG.gnewtn = 6.67e-8;
    end

    if ~exist(course_folder, 'dir')
        mkdir(course_folder);
    end

    filename = fullfile(input_folder, filemodel);

    %% 1. read data
    M = readmatrix(filename, 'FileType', 'text');
    M = M(all(isfinite(M), 2), :);

    if isempty(M)
        error('No numeric data found in model file: %s', filename);
    end

    if size(M, 2) < 8
        error('Input model must contain at least 8 columns.');
    end

    %% 2. ensure radius increases from center to surface
    if M(1,1) > M(end,1)
        M = flipud(M);
        fprintf('\n========== flipud: model sorted from center to surface ==========\n');
    end

    %% 3. build model matrix without g
    model0 = [
        M(:,1), ...          % r_km
        M(:,3), ...          % rho_gcm3
        10.0 .* M(:,4), ...  % lambda
        10.0 .* M(:,5), ...  % muM
        10.0 .* M(:,6), ...  % muK
        M(:,7), ...          % etaM_Pas
        M(:,8)               % etaK_Pas
    ];

    tol_r  = 1.0e-8;
    tol_mu = 1.0e-12;

    %% 4. use muM == 0 to find outer core
    idx0 = find(abs(model0(:,4)) < tol_mu);

    if isempty(idx0)
        error('Cannot find outer core: no row satisfies muM == 0.');
    end

    if any(diff(idx0) > 1)
        error('muM == 0 rows are not continuous. Please check the input model.');
    end

    idx_oc_start = idx0(1);
    idx_oc_end   = idx0(end);

    %% 5. split into inner core, outer core, mantle
    model_inner_raw  = model0(1:idx_oc_start-1, :);
    model_outer_raw  = model0(idx_oc_start:idx_oc_end, :);
    model_mantle_raw = model0(idx_oc_end+1:end, :);

    %% 6. pair rows: 2m-1 / 2m
    model_inner  = pair_model_part(model_inner_raw,  tol_r);
    model_outer  = pair_model_part(model_outer_raw,  tol_r);
    model_mantle = pair_model_part(model_mantle_raw, tol_r);

    %% 7. homogeneous model option
    if ihomo == 0

        %rho0 = 2.6;

        if ~isfield(GG, 'lamdas') || ~isfield(GG, 'mus')
            error('For ihomo == 0, GG.lamdas and GG.mus are required.');
        end

        % GG.lamdas, GG.mus are assumed to be Pa.
        % Output elastic unit is 10 * GPa, so Pa * 1e-8.
        rho_surface = model_mantle(end,2);
        lambda_surface = model_mantle(end,3);
        muM_surface    = model_mantle(end,4);
        muK_surface    = model_mantle(end,5);

        etaM_surface = model_mantle(end,6);
        etaK_surface = model_mantle(end,7);

        model_inner  = set_homo_part(model_inner,  GG.gnewtn, rho_surface, lambda_surface, muM_surface, muK_surface, etaM_surface, etaK_surface);
        model_outer  = set_homo_part(model_outer,  GG.gnewtn, rho_surface, lambda_surface, muM_surface, muK_surface, etaM_surface, etaK_surface);
        model_mantle = set_homo_part(model_mantle, GG.gnewtn, rho_surface, lambda_surface, muM_surface, muK_surface, etaM_surface, etaK_surface);

    elseif ihomo == 1
        %% 8. calculate g for the whole layered sphere
        % g must be calculated after merging all parts.
        % This follows the original Fortran logic:
        % first calculate g for the whole Earth model, then split files.
    
        n_inner  = size(model_inner,  1);
        n_outer  = size(model_outer,  1);
        n_mantle = size(model_mantle, 1);
    
        model_all = [model_inner; model_outer; model_mantle];
    
        g_all = calc_g_layered_sphere(model_all, GG.gnewtn);
    
        % insert g as column 2
        model_all = [model_all(:,1), g_all, model_all(:,2:end)];
    
        % split back to three output matrices
        model_inner  = model_all(1:n_inner, :);
        model_outer  = model_all(n_inner+1 : n_inner+n_outer, :);
        model_mantle = model_all(n_inner+n_outer+1 : n_inner+n_outer+n_mantle, :);
    end

    %% 9. output
    file_inner  = fullfile(course_folder, 'model1_incore.dat');
    file_outer  = fullfile(course_folder, 'model2_outcore.dat');
    file_mantle = fullfile(course_folder, 'model3_mantle.dat');

    write_matrix_model(file_inner,  model_inner);
    write_matrix_model(file_outer,  model_outer);
    write_matrix_model(file_mantle, model_mantle);

    %% 10. report
    fprintf('\n================ model.m report ================\n');
    fprintf('Input file          : %s\n', filename);
    fprintf('Output folder       : %s\n', course_folder);
    fprintf('ihomo               : %d\n', ihomo);
    fprintf('ICB radius          : %.6f km\n', model_outer(1,1));
    fprintf('CMB radius          : %.6f km\n', model_outer(end,1));
    fprintf('Inner core layers   : %d\n', size(model_inner,1)  / 2);
    fprintf('Outer core layers   : %d\n', size(model_outer,1)  / 2);
    fprintf('Mantle layers       : %d\n', size(model_mantle,1) / 2);
    fprintf('Total layers        : %d\n', ...
        size(model_inner,1)/2 + size(model_outer,1)/2 + size(model_mantle,1)/2);
    fprintf('================================================\n\n');

end


%% ========================================================================
%  Convert node matrix into paired layer matrix:
%      layer m = row 2m-1 -> row 2m
%% ========================================================================
function B = pair_model_part(A, tol_r)

    if size(A,1) < 2
        error('Input model part must contain at least 2 rows.');
    end

    % Repeat every node once
    B = repelem(A, 2, 1);

    % Remove first and last duplicated rows
    B = B(2:end-1, :);

    % Check layer thickness
    r1 = B(1:2:end, 1);
    r2 = B(2:2:end, 1);

    dr = r2 - r1;

    if any(dr < -tol_r)
        k = find(dr < -tol_r, 1);
        error(['Invalid layer %d: r_top < r_bottom.\n', ...
               'r_bottom = %.8f km, r_top = %.8f km'], ...
               k, r1(k), r2(k));
    end

    % Remove zero-thickness layers caused by duplicated radii
    keep = dr > tol_r;
    B = B(repelem(keep, 2), :);

    if mod(size(B,1), 2) ~= 0
        error('Paired model has odd row number after removing zero-thickness layers.');
    end

end


%% ========================================================================
%  Set homogeneous parameters, but keep original radii
%% ========================================================================
function A = set_homo_part(A, GNEWTN, rho_surface, lambda_surface, muM_surface, muK_surface, etaM_surface, etaK_surface)

    r = A(:,1);

    g = (4.0/3.0) * pi * GNEWTN * rho_surface .* (r .* 1.0e5);

    A = [
        r, ...
        g, ...
        rho_surface .* ones(size(r)), ...
        lambda_surface .* ones(size(r)), ...
        muM_surface    .* ones(size(r)), ...
        muK_surface    .* ones(size(r)), ...
        etaM_surface   .* ones(size(r)), ...
        etaK_surface   .* ones(size(r))
    ];

end


%% ========================================================================
%  Calculate gravity for the complete layered sphere
%
%  A before adding g:
%      1 r_km
%      2 rho_gcm3
%      3 lambda
%      4 muM
%      5 muK
%      6 etaM
%      7 etaK
%
%  g follows original Fortran logic:
%      g_bottom = DM0 * G / DR^2 * 1e5
%      DM0 = DM0 + 4/3*pi*rho_layer*(UR^3 - DR^3)
%      g_top = DM0 * G / UR^2 * 1e5
%% ========================================================================
function g = calc_g_layered_sphere(A, GNEWTN)

    if mod(size(A,1), 2) ~= 0
        error('Model row number must be even before calculating g.');
    end

    nlayer = size(A,1) / 2;
    g = zeros(size(A,1), 1);

    DM0 = 0.0;

    for j = 1:nlayer

        k1 = 2*j - 1;
        k2 = 2*j;

        DR = A(k1,1);     % bottom radius, km
        DP = A(k1,2);     % bottom density, g/cm^3

        UR = A(k2,1);     % top radius, km
        UP = A(k2,2);     % top density, g/cm^3

        if j == 1
            DM0 = 4.0/3.0 * pi * DP * DR^3;
        end

        if DR == 0
            g(k1) = 0.0;
        else
            g(k1) = DM0 * GNEWTN / DR^2 * 1.0e5;
        end

        rho_layer = 0.5 * (DP + UP);

        DM0 = DM0 + 4.0/3.0 * pi * rho_layer * (UR^3 - DR^3);

        g(k2) = DM0 * GNEWTN / UR^2 * 1.0e5;

    end

end


%% ========================================================================
%  Write matrix model
%
%  first line : nlayer
%  other lines:
%      r_km, g, rho, lambda, muM, muK, etaM, etaK
%% ========================================================================
function write_matrix_model(filename, A)

    fid = fopen(filename, 'w');

    if fid < 0
        error('Cannot open output file: %s', filename);
    end

    if mod(size(A,1), 2) ~= 0
        error('Output matrix row number must be even.');
    end

    nlayer = size(A,1) / 2;

    fprintf(fid, '%8d\n', nlayer);

    fmt = '%14.6f %14.6f %16.8e %16.8e %16.8e %16.8e %16.8e %16.8e\n';

    fprintf(fid, fmt, A.');

    fclose(fid);

end