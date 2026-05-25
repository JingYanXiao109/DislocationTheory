clear; clc; close all;

Fortran = readmatrix("FortranGRAVITY(OutputSample).dat");
Matlab  = readmatrix("grivitySample_M1.dat");

% 
L = Fortran(:,1);   % lon
B = Fortran(:,2);   % lat

% 
Geoid1   = Fortran(:,3);
Gravity1 = Fortran(:,4);

Geoid2   = Matlab(:,3);
Gravity2 = Matlab(:,4);

% 
dGeoid   = Geoid1 - Geoid2;
dGravity = Gravity1 - Gravity2;

%% ========= 判断是否为规则网格 =========
lon_u = unique(L);
lat_u = unique(B);

nlon = numel(lon_u);
nlat = numel(lat_u);

isGrid = (nlon * nlat == numel(L));

figure('Color','w','Position',[100 60 1200 900]);

if isGrid
    % -------- 规则网格：重构矩阵 --------
    % 注意：这里假定数据按经纬网顺序输出
    % 若发现图像上下颠倒，可对矩阵做 flipud
    
    [LonGrid, LatGrid] = meshgrid(lon_u, lat_u);

    % 用插值方式重建，避免 reshape 顺序不一致的问题
    Geoid1_g   = griddata(L, B, Geoid1,   LonGrid, LatGrid);
    Gravity1_g = griddata(L, B, Gravity1, LonGrid, LatGrid);
    Geoid2_g   = griddata(L, B, Geoid2,   LonGrid, LatGrid);
    Gravity2_g = griddata(L, B, Gravity2, LonGrid, LatGrid);
    dGeoid_g   = griddata(L, B, dGeoid,   LonGrid, LatGrid);
    dGravity_g = griddata(L, B, dGravity, LonGrid, LatGrid);

    % 统一色轴（前两行各自统一，差值单独统一）
    cgeo = [min([Geoid1; Geoid2]), max([Geoid1; Geoid2])];
    cgra = [min([Gravity1; Gravity2]), max([Gravity1; Gravity2])];
    cdgeo = max(abs(dGeoid));
    cdgra = max(abs(dGravity));

    % ===== 第1行 Fortran =====
    subplot(3,2,1)
    pcolor(LonGrid, LatGrid, Geoid1_g); shading interp;
    axis equal tight;
    colorbar;
    caxis(cgeo);
    title('Fortran Geoid');
    xlabel('Longitude'); ylabel('Latitude');

    subplot(3,2,2)
    pcolor(LonGrid, LatGrid, Gravity1_g); shading interp;
    axis equal tight;
    colorbar;
    caxis(cgra);
    title('Fortran Gravity');
    xlabel('Longitude'); ylabel('Latitude');

    % ===== 第2行 Matlab =====
    subplot(3,2,3)
    pcolor(LonGrid, LatGrid, Geoid2_g); shading interp;
    axis equal tight;
    colorbar;
    caxis(cgeo);
    title('Matlab Geoid');
    xlabel('Longitude'); ylabel('Latitude');

    subplot(3,2,4)
    pcolor(LonGrid, LatGrid, Gravity2_g); shading interp;
    axis equal tight;
    colorbar;
    caxis(cgra);
    title('Matlab Gravity');
    xlabel('Longitude'); ylabel('Latitude');

    % ===== 第3行 差值 =====
    subplot(3,2,5)
    pcolor(LonGrid, LatGrid, dGeoid_g); shading interp;
    axis equal tight;
    colorbar;
    caxis([-cdgeo, cdgeo]);
    title('Fortran - Matlab Geoid');
    xlabel('Longitude'); ylabel('Latitude');

    subplot(3,2,6)
    pcolor(LonGrid, LatGrid, dGravity_g); shading interp;
    axis equal tight;
    colorbar;
    caxis([-cdgra, cdgra]);
    title('Fortran - Matlab Gravity');
    xlabel('Longitude'); ylabel('Latitude');

else
    % -------- 非规则散点：用 scatter --------
    cgeo = [min([Geoid1; Geoid2]), max([Geoid1; Geoid2])];
    cgra = [min([Gravity1; Gravity2]), max([Gravity1; Gravity2])];
    cdgeo = max(abs(dGeoid));
    cdgra = max(abs(dGravity));

    subplot(3,2,1)
    scatter(L, B, 20, Geoid1, 'filled');
    axis equal tight; colorbar; caxis(cgeo);
    title('Fortran Geoid');
    xlabel('Longitude'); ylabel('Latitude');

    subplot(3,2,2)
    scatter(L, B, 20, Gravity1, 'filled');
    axis equal tight; colorbar; caxis(cgra);
    title('Fortran Gravity');
    xlabel('Longitude'); ylabel('Latitude');

    subplot(3,2,3)
    scatter(L, B, 20, Geoid2, 'filled');
    axis equal tight; colorbar; caxis(cgeo);
    title('Matlab Geoid');
    xlabel('Longitude'); ylabel('Latitude');

    subplot(3,2,4)
    scatter(L, B, 20, Gravity2, 'filled');
    axis equal tight; colorbar; caxis(cgra);
    title('Matlab Gravity');
    xlabel('Longitude'); ylabel('Latitude');

    subplot(3,2,5)
    scatter(L, B, 20, dGeoid, 'filled');
    axis equal tight; colorbar; caxis([-cdgeo, cdgeo]);
    title('Fortran - Matlab Geoid');
    xlabel('Longitude'); ylabel('Latitude');

    subplot(3,2,6)
    scatter(L, B, 20, dGravity, 'filled');
    axis equal tight; colorbar; caxis([-cdgra, cdgra]);
    title('Fortran - Matlab Gravity');
    xlabel('Longitude'); ylabel('Latitude');
end

colormap(jet);
sgtitle('Comparison of Fortran and Matlab Results');