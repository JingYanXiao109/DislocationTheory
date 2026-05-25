clc; clear; close all;
Model =1;%spherenolayer=0,spherelayer=1

depth =32;

stype = {'12','32','220','33'};
name  = {'Geoid','Gravity'};      % 子图标题用
outdir = fullfile(pwd,sprintf('fig_out_%d',Model));
do_save = true;                 % 是否保存图片
if do_save && ~exist(outdir,'dir'), mkdir(outdir); end

Tdir = sprintf('Tang2023_Strain_GF_%d',Model);
Sdir = sprintf('GREENFUNCTION');

for j = 1:numel(stype)
    % 路径：沿用你原来的结构
    Tang = fullfile(Tdir,sprintf('%d.0km',depth),sprintf('grnfn%s.dat',stype{j}));
    Sun  = fullfile(Sdir,sprintf('%dkm',depth),sprintf('grnfn%s.dat',stype{j}));

    T = readmatrix(Tang);
    S = readmatrix(Sun);

    % x 轴（各自的第一列；不强求一致）
    x1 = T(:,1);
    x2 = S(:,1);

    % 画图：每个 stype 一张 1×3 的图
    figure('Color','w','Position',[100 100 1100 360]);
    for k = 1:2
        % 选择对应分量（第2~4列）
        yT = T(:,1+k);
        yS = S(:,1+k);

        subplot(1,3,k);
        % 正确的写法：分别调用 semilogx，两条线
        semilogx(x1, yT, '-',  'LineWidth',1.6); hold on;
        semilogx(x2, yS, '--', 'LineWidth',1.6);
        grid on;

        xlabel('\theta (log)');
        ylabel(name{k});
        title(sprintf('%s  (type %s)', name{k}, stype{j}));
        legend({'Tang','Sun'}, 'Location','best', 'Box','off');
    end

    % 保存
    if do_save
        saveas(gcf, fullfile(outdir, sprintf('compare_%s.png', stype{j})));
        % 或更清晰：exportgraphics(gcf, fullfile(outdir, sprintf('compare_%s.png', stype{j})), 'Resolution',300);
    end
end
