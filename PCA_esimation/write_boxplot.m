% ———— 1. 准备示例数据 ————
% 这里模拟 7 种算法 (P=7)，每种算法有 n=400 次实验，
% 每次实验会产出 6 个指标 (M=6)，我们把它们想象成 “列1…列6”
P = 7;      % 算法数量
M = 6;      % 每种算法下的指标数量（即箱线图的组数）
n = 400;    % 每个条目的样本数

% 随机生成一个 P×n×M 的三维数组，
% 然后把它拆成 P 个 n×M 的矩阵
data = randn(P, n, M) - reshape(0:M-1, [1,1,M])*1.5 + reshape(0:P-1, [P,1,1])*0.2;

% 算法名称和指标名称
algNames = {'Alg1','Alg1+Alg2','Alg1+Alg2g','ALS','Alg1+ALS','OALS','Alg1+OALS'};
colNames = compose("col%02d", 1:M);

% ———— 2. 把数据拉平成向量，并构造分类变量 ————
Y = [];
Galg = [];
Gcol = [];

for i = 1:P
    % 对算法 i，取它的 n×M 矩阵，按列拉直
    Yi = reshape(squeeze(data(i,:,:)), [], 1);  % (n*M)x1
    % 算法分类：把 algNames{i} 重复 n*M 次
    Galgi = repmat( categorical(algNames(i)), n*M, 1 );
    % 指标分类：colNames 也要重复，每列 n 次，共 M 列
    Cols = repmat( categorical(colNames), n, 1 );  % n×M
    Gcoli = reshape(Cols, [], 1);
    
    % 累加
    Y     = [Y;     Yi];
    Galg  = [Galg;  Galgi];
    Gcol  = [Gcol;  Gcoli];
end

% ———— 3. 绘图 ————
figure('Position',[100 100 800 400]); 
hold on;

% 主函数：按算法分 x 轴，用指标分色
bc = boxchart(Galg, Y, ...
              'GroupByColor', Gcol, ...
              'BoxWidth', 0.6);
          
% 美化
xtickangle(45)                       % x 轴标签倾斜
ylabel('log of estimation error')    % y 轴标签
sgtitle(['n = ' num2str(n)], 'FontWeight','normal')  % 顶部大标题

% 手动指定 colormap（可选）
colors = lines(M);                   % M 种颜色
for k = 1:M
    bc(k).Color = colors(k,:);
end

% 添加图例
legend(colNames, 'Location','northeastoutside');

hold off;