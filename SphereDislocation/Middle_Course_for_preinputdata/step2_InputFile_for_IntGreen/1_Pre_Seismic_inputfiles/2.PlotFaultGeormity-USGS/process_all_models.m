%% 仅处理 USGS 断层模型数据，生成 GMT 绘图文件
% 作者: Auto-generated
% 日期: 2025

clc; clear;

%% 创建输出目录
output_dir = 'output';
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
    fprintf('创建输出目录: %s\n\n', output_dir);
end

%% 定义 USGS 模型输入文件
model_name = 'USGS';
input_file = 'Fault-QingSen7.6.dat';

%% 检查文件是否存在
if ~exist(input_file, 'file')
    fprintf('错误: 文件不存在 - %s\n', input_file);
    fprintf('请检查当前工作目录或输入文件路径。\n\n');
else
    %% 调用函数处理 USGS 模型
    try
        generate_gmt_from_dat(input_file, model_name, output_dir);
    catch ME
        fprintf('错误: 处理 %s 模型时出错\n', model_name);
        fprintf('错误信息: %s\n\n', ME.message);
    end
end
