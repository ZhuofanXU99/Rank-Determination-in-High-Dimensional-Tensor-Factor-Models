clear;
N = 100;
%K = 4; %
 K = 6;

%d = [20;20;20;20];%
 d= [20;20;20;20;20;20];

sigma = 1;
Tol = 1e-5;
MaxIter = 500;
d_prod = prod(d);

%w_max = [50, 100, 200, 400, 800]; % 
 w_max = [225,450,900,1800,3600];
r = 3;
M = length(w_max) ;

err_cpca = zeros(N, length(w_max) );
err_ico = zeros(N, length(w_max) );

li_w = {};

for i = 1:length(w_max)
    li_w{i} = [w_max(i), w_max(i)/1.1,w_max(i)/1.25];

    [error_cpca_recording_i, error_ico_recording_i] = simluation_CPCA_ICO_single(N, K, d,  r, li_w{i}, sigma, Tol, MaxIter);
    
    err_cpca(:,i) =  error_cpca_recording_i;
    err_ico(:,i) =  error_ico_recording_i;

end

algNames = {'CPCA','CPCA+ICO'};
colNames = compose("col%02d", 1:length(w_max));

P = 2;
data = zeros(P, N, M);
data(1, :, :) = log(err_cpca);   
data(2, :, :) = log(err_ico);

Y    = [];   % 存放所有误差
Galg = [];   % 存放方法分类
Gcol = [];   % 存放 w 值分类

for i = 1:P
    % 取第 i 个方法的 N×M 矩阵
    Mat = squeeze(data(i,:,:));    % N×M
    Yi  = Mat(:);                  % (N*M)×1
    
    % 方法分类：CPCA 或 ICO
    Galgi = repmat( categorical(algNames(i)), N*M, 1 );
    
    % w 值分类：对每列 w_max(i) 重复 N 次
    Cols  = repmat( categorical(colNames), N, 1 );  % N×M
    Gcoli = Cols(:);                               % (N*M)×1
    
    % 累加
    Y     = [Y;     Yi];
    Galg  = [Galg;  Galgi];
    Gcol  = [Gcol;  Gcoli];
end

% ———— 3. 画图
%figure('Position',[200 200 700 350]); hold on;
fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize =[fig_pos(3) fig_pos(4)];
bc = boxchart(Galg, Y, ...
              'GroupByColor', Gcol, ...
              'BoxWidth', 0.6);

% 美化
set(gca, 'XTickLabelRotation',0)
xlabel('Alg')
ylabel('Log HS Error')
title('CPCA vs CPCA+ ICO')
latex_labels = {
    '$$w=225.00$$', ...
    '$$w=450.00$$', ...
    '$$w=900.00$$', ...
    '$$w=1800.00$$', ...
    '$$w=3600.00$$'
};
legend(latex_labels,'Interpreter', 'latex');
% 自定义色彩（可选）
% colors = lines(M);
% for k = 1:M
%     bc(k).Color = colors(k,:);
% end
% 
% legend(colNames, 'Location','northeastoutside');
% hold off;