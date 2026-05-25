clear; clc; close all;

% ====== 工具箱路径（里面有 plot_diverging / symmetric_limits / redblue）======
addpath('G:\MyMatlabToolFunction');

% ================== 绘图参数 ==================
itype = 1;
AXIS_FONTSIZE   = 16;
LABEL_FONTSIZE  = 22;
CBAR_FONTSIZE   = 14;
TITLE_FONTSIZE  = 22;

subplot_size    = 180;
gap_x           = 50;   % 子图左右间距
gap_y           = 50;   % 子图上下间距
margin_left     = 80;
margin_right    = 80;
margin_top      = 80;
margin_bottom   = 60;
colorbar_width  = 15;
% =================================================

% ========== 选择数据文件与标题 ==========
switch itype
    case 1
        filename1 = 'okada_results_type1_10.dat';
        filename2 = 'sphere_results_type1.dat';
        title_str = '(a) Vertical Strike Dislocation';
    case 2
        filename1 = 'okada_results_type2.dat';
        filename2 = 'sphere_results_type2.dat';
        title_str = '(b) Vertical Dip Dislocation';
    case 3
        filename1 = 'okada_results_type3.dat';
        filename2 = 'sphere_results_type3.dat';
        title_str = '(c) Vertical Tensile Dislocation';
    case 4
        filename1 = 'okada_results_type4.dat';
        filename2 = 'sphere_results_type4.dat';
        title_str = '(d) Horizontal Tensile Dislocation';
end

if ~exist(filename1,'file') || ~exist(filename2,'file')
    error('数据文件不存在：%s 或 %s', filename1, filename2);
end

% ========== 读取数据 ==========
Odata  = readmatrix(filename1);   % Okada 半空间
Sphere = readmatrix(filename2);   % 球面解

% 假定两者在同一网格点上（经纬度相同）
x = Sphere(:,1);
y = Sphere(:,2);

% Okada 取：3,7,11,8,17,13,14 列
v1 = Odata(:,[3,7,11,8,17,13,14]);

% Sphere 取 3:end 中的前 7 列（与上面对应）
v2 = Sphere(:,3:9);

% 7 个分量的物理名称
name_okada = {'e_{zz}','e_{ee}','e_{nn}','e_{ne}', ...
              '\omega_{ne}','\omega_{zn}','\omega_{ze}'};
name_sph   = {'e_{rr}','e_{\theta\theta}','e_{\phi\phi}','e_{\theta\phi}', ...
              '\omega_{\theta\phi}','\omega_{r\theta}','\omega_{r\phi}'};

% 差值：-Okada + Sphere
v3 = v2 - v1;

set(groot, 'defaultTextFontName', 'Times New Roman');

% ========== 为每个分量计算共享色轴（基于 Okada + Sphere） ==========
ncol = 7;
clims = zeros(ncol,2);
for j = 1:ncol
    vals = [v1(:,j); v2(:,j)];       % 该分量的两种理论
    clims(j,:) = symmetric_limits(vals, 2);  % 2/98 百分位，对称 [-m,m]
end

% ===================== 图：3 × 7 =====================
nrow = 3;      % 行：1=Sphere, 2=Okada, 3=差值
fig_width  = ncol*subplot_size + (ncol-1)*gap_x + margin_left + margin_right + colorbar_width + 30;
fig_height = nrow*subplot_size + (nrow-1)*gap_y + margin_top + margin_bottom;

fig = figure('Position',[100,100,fig_width,fig_height],'Color','w');

for j = 1:ncol          % 每一列 = 一个物理分量
    for row = 1:nrow    % 行：Sphere / Okada / 差

        % 计算每个子图的位置
        left   = (margin_left + (j-1)*(subplot_size+gap_x)) / fig_width;
        bottom = (margin_bottom + (nrow-row)*(subplot_size+gap_y)) / fig_height;
        axes('Position',[left, bottom, subplot_size/fig_width, subplot_size/fig_height]);

        % 选择要画的数据和标题
        switch row
            case 1  % 第一行：球
                Vplot = v2(:,j);
                title_sub = name_sph{j};
            case 2  % 第二行：Okada
                Vplot = v1(:,j);
                title_sub = name_okada{j};
            case 3  % 第三行：差值
                Vplot = v3(:,j);
                title_sub = [name_okada{j} ' - ' name_sph{j}];
        end

        % ======= 调用你的绘图函数（使用插值：useReshape=false）=======
        % X, Y 为列向量；Vplot 为该分量；clims(j,:) 为该分量的对称色轴
        plot_diverging(x, y, Vplot, clims(j,:), ...
            'title',    title_sub, ...
            'fontsize', AXIS_FONTSIZE, ...
            'useReshape', false);   % ⭐ 使用 griddata 插值而不是 reshape

        % 坐标范围 & 刻度（按你之前的设定）
        xlim([89,91]);
        ylim([-1,1]);
        set(gca,'XTick',[89 90 91],'XTickLabel',{'89°E','90°E','91°E'});
        set(gca,'YTick',[-1 0 1],'YTickLabel',{'-1°N','0°N','1°N'});
        set(gca,'FontSize',AXIS_FONTSIZE,'FontName','Times New Roman');

        % 前面的子图都删掉 colorbar，只保留最后一个作为总色标
        if ~(row == nrow && j == ncol)
            ctmp = colorbar;
            delete(ctmp);
        end
    end
end

% ===== 把最后一个 colorbar 移到图的最右侧，作为总色标 =====
c = colorbar;
c.TickLabelInterpreter = 'latex';
c.FontSize = CBAR_FONTSIZE;
c.LineWidth = 1.5;

cbar_left   = (margin_left + ncol*(subplot_size+gap_x) + 5) / fig_width;
cbar_bottom = margin_bottom / fig_height;
cbar_h      = (subplot_size*nrow + gap_y*(nrow-1)) / fig_height;
c.Position  = [cbar_left, cbar_bottom, colorbar_width/fig_width, cbar_h];

% 总标题
sgtitle(title_str,'FontSize',TITLE_FONTSIZE,'FontWeight','bold');

% 保存
out_pdf = sprintf('comparestrain_type%d_3x7.pdf', itype);
out_png = sprintf('comparestrain_type%d_3x7.png', itype);
print(fig,out_pdf,'-dpdf','-r600');
print(fig,out_png,'-dpng','-r600');
fprintf('Saved:\n  %s\n  %s\n', out_pdf, out_png);
