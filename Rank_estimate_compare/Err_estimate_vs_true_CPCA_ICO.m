clear;
clc;

d = [20;20;20];
K = length(d);
T = 400;
w =  [9, 7, 5];
r = 3;
d_prod = prod(d);
sigma = 1;
Tol = 1e-4;
MaxIter = 250;
N = 500;

[li_cp_compo, li_A_true] = Generate_CP_component (d,K,r);


m = 100;
alpha = 0.005;
r_init = 10;
epsilon = Eps_by_Wishart_simulation(m,d_prod,T,alpha);
r_seq = zeros(N,1);
Froberr_cpca_true_r_recording = zeros(N,1);
Froberr_ico_true_r_recording = zeros(N,1);
Froberr_cpca_rER_recording = zeros(N,1);
Froberr_ico_rER_recording = zeros(N,1);

Angleerr_cpca_true_r_recording = zeros(N,1);
Angleerr_ico_true_r_recording = zeros(N,1);
Angleerr_cpca_rER_recording = zeros(N,1);
Angleerr_ico_rER_recording = zeros(N,1);

for i = 1:N
    disp(['Now is  ', num2str(i), ' / ', num2str(N), ' iteration']);

    Tensor_X = Generate_CP_Tensor(d, T, r, w, li_cp_compo, sigma);
    Cov_T = spike_cov_tensor(Tensor_X, T);
    S_T = reshape(Cov_T, d_prod, d_prod);

    [li_A_cpca_r, v_lambda_cpca_r] = CPCA (d, K, S_T, r);
    Froberr_cpca_true_r_recording(i) = cp_estimate_error_Frob (li_A_true, w, li_A_cpca_r,  v_lambda_cpca_r, r, K);
    [max_diff_norm, ~] = cp_estimate_error_angle_generalized (li_A_true, li_A_cpca_r, r, r, K) ;
    Angleerr_cpca_true_r_recording(i) = max_diff_norm;

    [li_A_ico_r, v_lambda_ico_r, ~] = ICO (K, r,  Cov_T, li_A_cpca_r, Tol, MaxIter);
    Froberr_ico_true_r_recording(i)= cp_estimate_error_Frob (li_A_true, w, li_A_ico_r, v_lambda_ico_r, r, K);
    [max_diff_norm, ~] = cp_estimate_error_angle_generalized (li_A_true,li_A_ico_r, r, r, K) ;
    Angleerr_ico_true_r_recording(i) = max_diff_norm;
    
    eig_S = eig(S_T);
    [rER, ~] =  ER_Struct_fixeps(eig_S, epsilon,r_init);
    r_seq(i) = rER;

    [li_A_cpca_rER, v_lambda_cpca_rER] = CPCA (d, K, S_T, rER);
    Froberr_cpca_rER_recording(i) = cp_estimate_error_Frob (li_A_true, w, li_A_cpca_rER,  v_lambda_cpca_rER, rER, K);
    [max_diff_norm, ~] = cp_estimate_error_angle_generalized (li_A_true, li_A_cpca_rER, rER, r, K) ;
    Angleerr_cpca_rER_recording(i) = max_diff_norm;
    
    [li_A_ico_rER, v_lambda_ico_rER, ~] = ICO (K, rER,  Cov_T, li_A_cpca_rER, Tol, MaxIter);
    Froberr_ico_rER_recording(i)= cp_estimate_error_Frob (li_A_true, w, li_A_ico_rER, v_lambda_ico_rER, rER, K);
    [max_diff_norm, ~] = cp_estimate_error_angle_generalized (li_A_true,li_A_ico_rER, rER, r, K) ;
    Angleerr_ico_rER_recording(i) = max_diff_norm;

    
end

M = 2;
algNames = {'CPCA','CPCA+ICO'};
colNames = compose("col%02d", 1:M);

Froberr_cpca = [Froberr_cpca_true_r_recording, Froberr_cpca_rER_recording];
Froberr_ico = [Froberr_ico_true_r_recording, Froberr_ico_rER_recording];

P = 2;
data = zeros(P, N, 2);
data(1, :, :) = log(Froberr_cpca);   
data(2, :, :) = log(Froberr_ico);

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
title('CPCA, CPCA+ ICO: True Rank vs Estimated Rank')
latex_labels = {
    'True Rank', ...
    'Estimated Rank', ...
};

legend(latex_labels,'Interpreter', 'latex');
hold off;
% -------------------------------------------

M = 2;
algNames = {'CPCA','CPCA+ICO'};
colNames = compose("col%02d", 1:M);

Angleerr_cpca = [Angleerr_cpca_true_r_recording, Angleerr_cpca_rER_recording];
Angleerr_ico = [Angleerr_ico_true_r_recording, Angleerr_ico_rER_recording];

P = 2;
data = zeros(P, N, 2);
data(1, :, :) = log(Angleerr_cpca);   
data(2, :, :) = log(Angleerr_ico);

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
ylabel('Log Angle Error')
title('CPCA, CPCA+ ICO: True Rank vs Estimated Rank')
latex_labels = {
    'True Rank', ...
    'Estimated Rank', ...
};

legend(latex_labels,'Interpreter', 'latex');
hold off;

