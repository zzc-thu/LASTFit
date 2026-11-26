clear all
load('C:\Users\zzc\Desktop\vadition case\sinM6A1\Lee_P_S_Li.dat')
load('C:\Users\zzc\Desktop\vadition case\sinM6A1\Lee_P_S_Zhu.dat')
figure 
plot(Lee_P_S_Zhu(:,1), Lee_P_S_Zhu(:,2), 'r-', 'LineWidth', 2); hold on 
scatter(Lee_P_S_Li(:,1), Lee_P_S_Li(:,2), 50, 'blue', 'LineWidth', 1) 
 
% 横纵轴标签设置为斜体（FontAngle='italic'） 
xlabel('s', 'FontName', 'Times New Roman', 'FontSize', 20, 'FontAngle', 'italic'); 
ylabel('P_w/P_\infty', 'FontName', 'Times New Roman', 'FontSize', 20, 'FontAngle', 'italic'); 
 
% 添加正上方标题文本 
title('Steady wall pressure in the leeward section', 'FontName', 'Times New Roman', 'FontSize', 15, 'FontWeight', 'normal'); 
 
legend('Present', 'Li', 'Location', 'best', 'FontSize', 20); 
% saveas(gcf, 'Compare_P_M6A1_leeward', 'png'); 
%%
clear all
load('windward_P_Li.dat')
load('C:\Users\zzc\Desktop\vadition case\sinM6A1\Wind_P_S_Zhu.dat')
figure 
plot(windward_P_Li(:,1), windward_P_Li(:,2), 'r-', 'LineWidth', 2); hold on 
scatter(Wind_P_S_Zhu(:,1), Wind_P_S_Zhu(:,2), 50, 'blue', 'LineWidth', 1) 
 
% 横纵轴标签设置为斜体（FontAngle='italic'） 
xlabel('s', 'FontName', 'Times New Roman', 'FontSize', 20, 'FontAngle', 'italic'); 
ylabel('P_w/P_\infty', 'FontName', 'Times New Roman', 'FontSize', 20, 'FontAngle', 'italic'); 
 
% 添加正上方标题文本 
title('Steady wall pressure in the windward section', 'FontName', 'Times New Roman', 'FontSize', 15, 'FontWeight', 'normal'); 
 
legend('Li', 'Zhu', 'Location', 'best', 'FontSize', 20); 
saveas(gcf, 'Compare_P_M6A1_windward', 'png'); 
%%
%% 清空工作区和图形窗口
clear all; close all; clc;

% 加载数据文件
data_path = 'C:\Users\zzc\Desktop\vadition case\sinM6A1\';

try
    % 加载数据
    Lee_P_S_Li = load(fullfile(data_path, 'Lee_P_S_Li.dat'));
    Lee_P_S_Zhu = load(fullfile(data_path, 'Lee_P_S_Zhu.dat'));
catch ME
    error('文件加载失败，请检查文件路径和文件名是否正确。错误信息：%s', ME.message);
end

% 创建图形
figure('Position', [50, 50, 900, 700]); % 增大图形窗口大小
% figure
% 绘制Zhu数据（红色实线）
plot(Lee_P_S_Zhu(:,1), Lee_P_S_Zhu(:,2), 'r-', ...
    'LineWidth',4, ...
    'DisplayName', 'Present');

hold on;

% 绘制Li数据（蓝色散点）
scatter(Lee_P_S_Li(:,1), Lee_P_S_Li(:,2), ...
    80, ...                    % 增大散点大小
    'blue', ...
    'LineWidth', 1.5, ...
    'DisplayName', 'Li');

hold off;

% 图形美化 - 特别注意：放大了坐标轴标题
% 设置横坐标标签（使用更大字体）
xlabel('s', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 28, ...        % 从20增大到28
    'FontAngle', 'italic', ...
    'FontWeight', 'bold');

% 设置纵坐标标签（使用更大字体）
ylabel('P_w/P_\infty', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 28, ...        % 从20增大到28
    'FontAngle', 'italic', ...
    'FontWeight', 'bold');

% 设置标题（适度增大）
title('Steady Wall Pressure in the Leeward Section', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 15, ...        % 从18增大到22
    'FontWeight', 'normal', ...
    'Interpreter', 'none');

% 添加图例（适度增大）
legend('Location', 'best', ...
    'FontSize',30, ...        % 从16增大到20
    'FontName', 'Times New Roman', ...
    'Box', 'off');

% 设置坐标轴属性
grid on;
box on;

% 设置坐标轴刻度字体（适度增大）
set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 18, ...        % 从14增大到18
    'LineWidth', 1.5, ...
    'GridLineStyle', ':', ...  % 虚线网格
    'GridAlpha', 0.3);         % 网格透明度

% 调整坐标轴
% xlim([min([Lee_P_S_Zhu(:,1); Lee_P_S_Li(:,1)]), ...
%       max([Lee_P_S_Zhu(:,1); Lee_P_S_Li(:,1)])]);
% ylim([min([Lee_P_S_Zhu(:,2); Lee_P_S_Li(:,2)]), ...
%       max([Lee_P_S_Zhu(:,2); Lee_P_S_Li(:,2)])]);

% 可选：添加坐标轴标签与图形之间的额外间距
% set(get(gca, 'XLabel'), 'Units', 'normalized', 'Position', [0.5, -0.08, 0]);
% set(get(gca, 'YLabel'), 'Units', 'normalized', 'Position', [-0.08, 0.5, 0]);

% 保存图形
output_path = fullfile(data_path, 'Compare_P_M6A1_leeward.png');
try
    exportgraphics(gcf, output_path, 'Resolution', 300);
    fprintf('图形已保存至：%s\n', output_path);
catch
    saveas(gcf, output_path);
    fprintf('图形已保存至：%s\n', output_path);
end

disp('绘图完成！');
%% 清空工作区和图形窗口
clear all; close all; clc;

% 加载数据文件
data_path = 'C:\Users\zzc\Desktop\vadition case\sinM6A1\';

try
    % 加载数据
    Wind_P_S_Li = load(fullfile(data_path, 'Wind_P_S_Li.dat'));
    Wind_P_S_Zhu = load(fullfile(data_path, 'Wind_P_S_Zhu.dat'));
catch ME
    error('文件加载失败，请检查文件路径和文件名是否正确。错误信息：%s', ME.message);
end

% 创建图形
figure('Position', [50, 50, 900, 700]); % 增大图形窗口大小
% figure
% 绘制Zhu数据（红色实线）
plot(Wind_P_S_Zhu(:,1), Wind_P_S_Zhu(:,2), 'r-', ...
    'LineWidth',4, ...
    'DisplayName', 'Present');

hold on;

% 绘制Li数据（蓝色散点）
scatter(Wind_P_S_Li(:,1), Wind_P_S_Li(:,2), ...
    80, ...                    % 增大散点大小
    'blue', ...
    'LineWidth', 1.5, ...
    'DisplayName', 'Li');

hold off;

% 图形美化 - 特别注意：放大了坐标轴标题
% 设置横坐标标签（使用更大字体）
xlabel('s', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 28, ...        % 从20增大到28
    'FontAngle', 'italic', ...
    'FontWeight', 'bold');

% 设置纵坐标标签（使用更大字体）
ylabel('P_w/P_\infty', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 28, ...        % 从20增大到28
    'FontAngle', 'italic', ...
    'FontWeight', 'bold');

% 设置标题（适度增大）
title('Steady Wall Pressure in the Windward Section', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 15, ...        % 从18增大到22
    'FontWeight', 'normal', ...
    'Interpreter', 'none');

% 添加图例（适度增大）
legend('Location', 'best', ...
    'FontSize',30, ...        % 从16增大到20
    'FontName', 'Times New Roman', ...
    'Box', 'off');

% 设置坐标轴属性
grid on;
box on;

% 设置坐标轴刻度字体（适度增大）
set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 18, ...        % 从14增大到18
    'LineWidth', 1.5, ...
    'GridLineStyle', ':', ...  % 虚线网格
    'GridAlpha', 0.3);         % 网格透明度

% 调整坐标轴
% xlim([min([Lee_P_S_Zhu(:,1); Lee_P_S_Li(:,1)]), ...
%       max([Lee_P_S_Zhu(:,1); Lee_P_S_Li(:,1)])]);
% ylim([min([Lee_P_S_Zhu(:,2); Lee_P_S_Li(:,2)]), ...
%       max([Lee_P_S_Zhu(:,2); Lee_P_S_Li(:,2)])]);

% 可选：添加坐标轴标签与图形之间的额外间距
% set(get(gca, 'XLabel'), 'Units', 'normalized', 'Position', [0.5, -0.08, 0]);
% set(get(gca, 'YLabel'), 'Units', 'normalized', 'Position', [-0.08, 0.5, 0]);

% 保存图形
output_path = fullfile(data_path, 'Compare_P_M6A1_Windward.png');
try
    exportgraphics(gcf, output_path, 'Resolution', 300);
    fprintf('图形已保存至：%s\n', output_path);
catch
    saveas(gcf, output_path);
    fprintf('图形已保存至：%s\n', output_path);
end

disp('绘图完成！');