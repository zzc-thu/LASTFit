clear all
clc
data1 = importdata('W_shock_present.dat');  
data2 = importdata('W_shock_Zhong.dat'); 
data3 = importdata('W_surface_pre.dat');  
data4 = importdata('W_surface_Zhong.dat'); 

W_shock_present = data1.data; 
W_shock_Zhong = data2.data; 
W_surface_present = data3.data; 
W_surface_Zhong = data4.data; 
%%
figure 
plot(W_surface_present(:,1), W_surface_present(:,2), 'b-', 'LineWidth', 2); hold on 
plot(W_shock_present(:,1), W_shock_present(:,2), 'r-', 'LineWidth', 2); hold on 
scatter(W_surface_Zhong(:,1), W_surface_Zhong(:,2), 50, 'b', 'LineWidth', 1);hold on;
scatter(W_shock_Zhong(:,1), W_shock_Zhong(:,2), 50, 'r', 'LineWidth', 1);hold on;
ylim([-75 5])
xlabel('x', 'FontName', 'Times New Roman', 'FontSize', 20, 'FontAngle', 'italic');
ylabel('\omega', 'FontName', 'Times New Roman', 'FontSize', 20); 
 
% 添加正上方标题文本 
% title('Comparison of pressure coefficients along a cylinder surface', 'FontName', 'Times New Roman', 'FontSize', 15, 'FontWeight', 'normal'); 
 
% legend('Zhong-2D','Zhu-3D-per(spanwise)', 'Experiment', 'Location', 'best', 'FontName', 'Times New Roman', 'FontSize', 20); 
legend('Zhu-on surface', 'Zhu-behind shock', ...
       'Zhong-on surface', 'Zhong-behind shock', ...
       'Location', 'best', ...
       'FontName', 'Times New Roman', 'FontSize', 20);
 
% legend('boxoff'); % 独立语句关闭当前图例边框
 saveas(gcf, 'Compare_W', 'png'); 

