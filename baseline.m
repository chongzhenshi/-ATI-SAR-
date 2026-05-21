%% 星载 ATI-SAR 系统洋流测速误差仿真
% 几何误差&基线误差: 对比 40°/50° 视角，分析 20~50m 基线的影响
clear; clc; close all;

%% 1. 系统核心物理参数设置
GM = 3.986004418e14; 
c = 3e8;                % 光速
fc = 9.6e9;             % 载频 (X波段)
lambda = c/fc;          % 波长
Re = 6371e3;            % 地球半径
H_orbit = 300e3;        % 轨道高度 (m)
a = Re + H_orbit;       % 卫星轨道半径 (m)
V = sqrt(GM/a);         % 卫星运行速度
B_max = 1;              % 最大基线控制误差 (m)

% 仿真目标范围
theta_list = [40, 50];  % 雷达视角 (度)
d_list = 20:5:50;       % 基线长度范围 20~50m

%% 2. 规范绘图显示参数
font_CN = 'SimSun';           
font_EN = 'Times New Roman';  
font_size = 10.5;             
line_width = 1.5;             
axes_line_width = 1.0;        
colors = lines(length(d_list));  

%% 第一部分：与基线/视角相关的测量误差分析
plot_configs = {
    {'y轴方向测量误差', 'y轴方向测量误差/m', linspace(0, 0.020, 100), 'By'},
    {'z轴方向测量误差', 'z轴方向测量误差/m', linspace(0, 0.020, 100), 'Bz'},
    {'高度测量误差',   '高度测量误差/m',   linspace(0, 100, 100),   'h'},
    {'轨道半径测量误差','轨道半径测量误差/m', linspace(0, 5, 100),     'a'},
    {'斜距测量误差',   '斜距测量误差/m',   linspace(0, 10, 100),    'R'},
    {'基线长度测量误差','沿航迹间距(基线)测量误差/m', linspace(0, 0.020, 100), 'd_err'}
};

for k = 1:length(plot_configs)
    cfg = plot_configs{k};
    x_data = cfg{3};
    error_type = cfg{4};
    
     
    figure('Name', cfg{1}, 'Position', [100+k*20, 100+k*20, 950, 400]);
    
    % 遍历 40° 和 50° 生成左右子图
    for t_idx = 1:length(theta_list)
        theta_deg = theta_list(t_idx);
        theta = theta_deg * pi / 180;
        
        subplot(1, 2, t_idx); hold on;
        
        % 计算该视角下的参数
        R = a*cos(theta) - sqrt((a*cos(theta))^2 - a^2 + Re^2);
        worst_case_bracket = (B_max/2) * (-1 + 1/tan(theta)); 
        
        % 遍历不同基线长度 d
        for d_idx = 1:length(d_list)
            d = d_list(d_idx);
            V_rm = (lambda * V) / (4 * d);     % 计算最大不模糊速度 Vrm
            
            % 根据不同误差类型计算相对误差(取绝对值 原因在那个角度大于45度就会变成负数)
            switch error_type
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
                case 'd_err'
                    y_data = abs((4 * V_rm / (lambda * V)) .* x_data);
            end
            
            plot(x_data, y_data, 'Color', colors(d_idx,:), 'LineWidth', line_width, ...
                 'DisplayName', ['d = ', num2str(d), ' m']);
        end
        
        % 图形格式化
        FormatAxes(gca, font_CN, font_size, axes_line_width);
        if max(x_data) == 0.020
            set(gca, 'XTick', 0:0.005:0.020); 
        end
        xlabel(cfg{2}, 'FontName', font_CN);
        ylabel('测速相对误差', 'FontName', font_CN);
        title(sprintf('%s (\\theta = %d^{\\circ})', cfg{1}, theta_deg), ...
            'FontWeight', 'normal', 'FontName', font_CN);
        
        lgd = legend('Location', 'best');
        set(lgd, 'FontName', font_EN, 'FontSize', 9, 'Box', 'off');
    end
end

%% 第二部分：独立系统误差 (与视角和基线长度均无关)
figure('Name', '通道相位误差');
err_phi_deg = linspace(0, 20, 100);
rel_err_phi = abs((err_phi_deg * pi / 180) / pi);
plot(err_phi_deg, rel_err_phi, 'b-', 'LineWidth', line_width);
FormatAxes(gca, font_CN, font_size, axes_line_width); 
xlabel('最大通道相位误差/^{\circ}', 'FontName', font_CN);
ylabel('测速相对误差', 'FontName', font_CN);
title('通道相位误差 (与 \theta, d 无关)', 'FontWeight', 'normal', 'FontName', font_CN);


%% 第三部分：信号质量误差
NL_list = [10, 20, 30];   
nl_colors = ['r', 'b', 'g'];
line_styles = {'-', '--', '-.'}; 

% (a) SNR 影响 (仅命名，保持默认窗口大小)
figure('Name', 'SNR 对应的相对测速误差'); hold on;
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
title('不同 SNR 对应的相对测速误差', 'FontWeight', 'normal', 'FontName', font_CN);
lgd1 = legend('Location', 'best');
set(lgd1, 'FontName', font_EN, 'FontSize', 9, 'Box', 'off');

% (b) 相干系数影响 (仅命名，保持默认窗口大小)
figure('Name', '相干系数对应的相对测速误差'); hold on;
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
title('不同相干系数下的相对测速误差', 'FontWeight', 'normal', 'FontName', font_CN);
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