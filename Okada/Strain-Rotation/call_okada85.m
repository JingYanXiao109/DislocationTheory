clear;clc;
% === 生成观测点网格 ===
[E,N] = meshgrid(linspace(-125,125,100));

%different seismic source
itype = 1;

% === Okada85 输出 ===
if itype == 1
    %     Wez, Wen, Wee] = okada85(E, N, 32, 90, 90, 20, 15, 180, 0.001, 0);
    % 12型参数: depth, strike, dip, L, W, rake, slip, tensile
    [ux, uy, uz, ...
        Ezz, Enn, Eee, Ene, Ezn, Eze, ...
        Wne, Wzn, Wze] = okada85(E, N, 32, 90, 90, 20, 15, 180, 0.001, 0);
elseif itype == 2
        % 32型参数: depth, strike, dip, L, W, rake, slip, tensile
      [ux, uy, uz, ...
        Ezz, Enn, Eee, Ene, Ezn, Eze, ...
        Wne, Wzn, Wze]  = okada85(E, N, 32, 90, 90, 20, 15, -90, 0.001, 0);
elseif itype == 3
    % %220型
      [ux, uy, uz, ...
        Ezz, Enn, Eee, Ene, Ezn, Eze, ...
        Wne, Wzn, Wze]  = okada85(E, N, 32, 90, 90, 20, 15, -90, 0, 0.001);
elseif itype==4
    % %33
      [ux, uy, uz, ...
        Ezz, Enn, Eee, Ene, Ezn, Eze, ...
        Wne, Wzn, Wze]  = okada85(E, N, 32, 0, 0, 20, 15, 0, 0, 0.001);
end



% === 写入文件（根据 itype 命名） ===
outfile = sprintf('okada_results_type%d.dat',itype);
fileID = fopen(outfile, 'w');


% 写入表头
fprintf(fileID, '%%  E(°)  N(°)  ux, uy, uz, Ezz, Enn, Eee, Ene, Ezn, Eze, Wne, Wzn, Wze\n');

% 拼接数据（20列）
data1 = [E(:), N(:), ...
        ux(:), uy(:), uz(:), ...
        Ezz(:), Enn(:), Eee(:), Ene(:), Ezn(:), Eze(:), ...
        Wne(:), Wzn(:), Wze(:)];

% 格式控制：2 float + 18 scientific
fmt = ['%10.4f %10.4f ', repmat('%13.6e ', 1, 12), '\n'];

% 写入数据
fprintf(fileID, fmt, data1');
fclose(fileID);


