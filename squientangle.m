%==========================================================================
% 星载 ATI-SAR 系统洋流测速误差仿真 (论文出版级格式化代码)
% 更新：1. 支持多斜视角(30°-50°, 步长5°)在同一张图内对比
%       2. 强制所有相对误差取绝对值，保证误差不为负数
%       3. 单条折线配色调整为蓝色
%==========================================================================
clear; clc; close all;

%% 1. 系统核心参数设置
GM = 3.986004418e14; 
c = 3e8;                % 光速 
Re = 6371e3;            % 地球半径
fc = 9.6e9;             % 载频 
lambda = c/fc;          % 波长 
h_avg = 3000;           % 海拔高度 (m)
H_orbit = 300e3;        % 轨道高度 (m)
a = Re + H_orbit;       % 卫星轨道半径 (m)
B_max = 1;              % 最大基线控制误差 (m)
V = sqrt(GM/a);         % 卫星与目标之间的相对速度计算
d = 30;                 % 基线长度 
% 根据公式计算最大不模糊速度 Vrm
V_rm = (lambda * V) / (4 * d);

% --- 定义视角列表 ---
theta_list_deg = 30:5:50;
num_theta = length(theta_list_deg);

%% 2. 规范绘图显示参数
font_CN = 'SimSun';           % 中文使用宋体
font_EN = 'Times New Roman';  % 英文数字使用 Times New Roman
font_size = 10.5;             % 对应五号字体
line_width = 1.5;             % 曲线线宽
axes_line_width = 1.0;        % 坐标轴边框线宽
colors = lines(num_theta);    % 生成区分不同视角的颜色矩阵

%% 3. 绘制【受视角影响】的误差曲线 (合并在同一张图)
% 使用元胞数组统一管理绘图配置: {图标题, X轴标签, X轴数据范围, 误差类型标识}
plot_configs = {
    {'y轴方向测量误差', 'y轴方向测量误差/m', linspace(0, 0.020, 100), 'By'},
    {'z轴方向测量误差', 'z轴方向测量误差/m', linspace(0, 0.020, 100), 'Bz'},
    {'高度测量误差',   '高度测量误差/m',   linspace(0, 100, 100),   'h'},
    {'轨道半径测量误差','轨道半径测量误差/m', linspace(0, 5, 100),     'a'},
    {'斜距测量误差',   '斜距测量误差/m',   linspace(0, 10, 100),    'R'}
};

for k = 1:length(plot_configs)
    figure; hold on;
    cfg = plot_configs{k};
    x_data = cfg{3};
    
    % 遍历不同视角计算并绘图
    for i = 1:num_theta
        theta_deg = theta_list_deg(i);
        theta = theta_deg * pi / 180;
        
        % 随视角动态更新的几何参数
        R = a*cos(theta) - sqrt((a*cos(theta))^2 - a^2 + Re^2);
        worst_case_bracket = (B_max/2) * (-1 + 1/tan(theta)); 
        
        % 根据公式计算各类误差 (使用 abs() 确保误差幅度不为负)
        switch cfg{4}
            case 'By'
                y_data = abs((2/lambda) * sin(theta) .* x_data);
            case 'Bz'
                y_data = abs((2/lambda) * cos(theta) .* x_data);
            case 'h'
                y_data = abs((4 * Re / (lambda * a * R)) * worst_case_bracket .* x_data);
            case 'a'
                factor_a = abs(1/R - cos(theta)/a);
                y_data = abs((4 / lambda) * factor_a * worst_case_bracket .* x_data);
            case 'R'
                factor_R = abs(1/a - cos(theta)/R);
                y_data = abs((4 / lambda) * factor_R * worst_case_bracket .* x_data);
        end
        
        % 绘制当前视角的曲线，DisplayName用于后续生成Legend
        plot(x_data, y_data, 'Color', colors(i,:), 'LineWidth', line_width, ...
             'DisplayName', [num2str(theta_deg), '^{\circ}']);
    end
    
    % 图形格式化
    FormatAxes(gca, font_CN, font_size, axes_line_width);
    if max(x_data) == 0.020
        set(gca, 'XTick', 0:0.005:0.020); % 保持原代码的刻度习惯
    end
    xlabel(cfg{2}, 'FontName', font_CN);
    ylabel('测速相对误差', 'FontName', font_CN);
    title(cfg{1}, 'FontWeight', 'normal');
    
    % 添加图例
    lgd = legend('Location', 'best');
    set(lgd, 'FontName', font_EN, 'FontSize', 9, 'Box', 'off');
end


%% 4. 绘制【不受视角影响】的误差曲线 (仅绘制单条线)
% 说明：通道相位和基线间距的相对误差在数学模型中与斜视角 theta 无关

% (a) 通道相位误差 (更改为蓝色 b-)
figure;
err_phi_deg = linspace(0, 20, 100);
rel_err_phi = abs((err_phi_deg * pi / 180) / pi);
plot(err_phi_deg, rel_err_phi, 'b-', 'LineWidth', line_width);
FormatAxes(gca, font_CN, font_size, axes_line_width); 
xlabel('最大通道相位误差/^{\circ}', 'FontName', font_CN);
ylabel('测速相对误差', 'FontName', font_CN);
title('通道相位误差 (与视角无关)', 'FontWeight', 'normal');

% (b) 沿航迹间距测量误差 (基线长度) (更改为蓝色 b-)
figure;
err_d = linspace(0, 0.020, 100); 
rel_err_d = abs((4 * V_rm / (lambda * V)) .* err_d);
plot(err_d, rel_err_d, 'b-', 'LineWidth', line_width);
FormatAxes(gca, font_CN, font_size, axes_line_width);
set(gca, 'XTick', 0:0.005:0.020);
xlabel('沿航迹间距测量误差/m', 'FontName', font_CN);
ylabel('测速相对误差', 'FontName', font_CN);
title('基线长度测量误差 (与视角无关)', 'FontWeight', 'normal');


%% 5. 绘制测速误差与 SNR 及相干系数关系图 (与视数NL有关)

NL_list = [10, 20, 30];   
nl_colors = ['r', 'b', 'g'];
line_styles = {'-', '--', '-.'}; 

% (a) SNR 影响
figure; hold on;
snr_db = linspace(15, 30, 100);
snr_linear = 10.^(snr_db / 10);
gamma_snr = snr_linear ./ (1 + snr_linear); 

for i = 1:length(NL_list)
    NL = NL_list(i);
    sigma_phi = (1 / sqrt(2 * NL)) * (sqrt(1 - gamma_snr.^2) ./ gamma_snr);
    plot(snr_db, abs(sigma_phi / pi), 'Color', nl_colors(i), 'LineStyle', line_styles{i}, ...
        'LineWidth', line_width, 'DisplayName', ['NL=', num2str(NL)]);
end
FormatAxes(gca, font_CN, font_size, axes_line_width);
xlabel('SNR/dB', 'FontName', font_EN);
ylabel('相对测速误差', 'FontName', font_CN);
title('不同 SNR 对应的相对测速误差', 'FontWeight', 'normal');
lgd1 = legend('Location', 'best');
set(lgd1, 'FontName', font_EN, 'FontSize', 9, 'Box', 'off');

% (b) 相干系数影响
figure; hold on;
gamma_vals = linspace(0.5, 1.0, 100);
gamma_vals(gamma_vals == 1) = 0.9999; % 防除零错误

for i = 1:length(NL_list)
    NL = NL_list(i);
    sigma_phi_gamma = (1 / sqrt(2 * NL)) * (sqrt(1 - gamma_vals.^2) ./ gamma_vals);
    plot(gamma_vals, abs(sigma_phi_gamma / pi), 'Color', nl_colors(i), 'LineStyle', line_styles{i}, ...
        'LineWidth', line_width, 'DisplayName', ['NL=', num2str(NL)]);
end
FormatAxes(gca, font_CN, font_size, axes_line_width);
xlabel('相干系数', 'FontName', font_CN);
ylabel('相对测速误差', 'FontName', font_CN);
title('不同相干系数下的相对测速误差', 'FontWeight', 'normal');
lgd2 = legend('Location', 'best');
set(lgd2, 'FontName', font_EN, 'FontSize', 9, 'Box', 'off');


%% 子函数：规范化坐标轴格式
function FormatAxes(ax, fontName, fontSize, lineWidth)
    set(ax, 'FontName', fontName);       
    set(ax, 'FontSize', fontSize);       
    set(ax, 'LineWidth', lineWidth);     
    set(ax, 'Box', 'on');                
    set(ax, 'TickDir', 'in');            
    set(ax, 'TickLength', [0.015 0.025]);
    
    grid on;                             
    set(ax, 'GridLineStyle', '--');      
    set(ax, 'GridAlpha', 0.4);           
end