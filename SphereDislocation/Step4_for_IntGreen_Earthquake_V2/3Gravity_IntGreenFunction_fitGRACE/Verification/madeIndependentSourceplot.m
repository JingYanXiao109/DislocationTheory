clc; clear; close all;
addpath('G:\MyMatlabToolFunction');

sourcetype = {'12', '32', '220', '33'};

name_disp = {'u_e','u_n','u_z'};
name_sr   = {'E_{zz}','E_{nn}','E_{ee}','E_{ne}', ...
             'W_{ne}','W_{zn}','W_{ze}'};
rowNames  = {'Sphere','Okada','S-O'};

for j = 1:4   % 要 4 种源型就改成 1:4
    stype = sourcetype{j};

    %% 1. 读数据
    SDpath  = fullfile(pwd,'Tang2023_M0_Displacement', ...
                       sprintf('S1%s.dat', stype));
    SSRpath = fullfile(pwd,'Tang2023_M0_Strain-Rotation', ...
                       sprintf('sphere_results_type%s.dat', stype));
    Opath   = fullfile(pwd,'Okada1985', ...
                       sprintf('okada_results_type%d.dat', j));

    SD  = readmatrix(SDpath);
    SSR = readmatrix(SSRpath);
    O   = readmatrix(Opath);

    x = SD(:,1); y = SD(:,2);

    % 位移
    U_s = SD(:,3:5);
    U_o = O(:,3:5)*1000;
    U_d = U_s - U_o;

    % 应变-旋转
    S_sr = SSR(:,3:9);
    O_sr = [O(:,6:9), O(:,12:14)];
    D_sr = S_sr - O_sr;

    %% 2. 位移 3×3
    fig1 = plot_disp_3x3_panel(x, y, U_s, U_o, U_d, ...
        'names', name_disp, ...
        'rowNames', rowNames, ...
        'useReshape', true);
    sgtitle(sprintf('Displacement compare (type %s)', stype), ...
        'FontSize', 18, 'FontName','Times New Roman');
    exportgraphics(fig1, sprintf('disp_panel_3x3_type_%s.png', stype), ...
        'Resolution', 600);
    close(fig1);

    %% 3. 应变-旋转 3×7
    fig2 = plot_strainrot_3x7_panel(x, y, S_sr, O_sr, D_sr, ...
        'names', name_sr, ...
        'rowNames', rowNames, ...
        'useReshape', true);
    sgtitle(sprintf('Strain-Rotation compare (type %s)', stype), ...
        'FontSize', 18, 'FontName','Times New Roman');
    exportgraphics(fig2, sprintf('sr_panel_3x7_type_%s.png', stype), ...
        'Resolution', 600);
    close(fig2);
end
