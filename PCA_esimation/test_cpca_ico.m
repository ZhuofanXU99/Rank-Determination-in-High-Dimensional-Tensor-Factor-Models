clear;
N = 50;
K = 3; %K = 2;

T = 48; % T = 400;
d = [80;60;8]; %d = [20;20;20]; %d= [20;20];
r = 3;
w = [12;10;7]; %w = [14, 14/1.1, 14/1.25]; %w = [3; 3/1.1 ;3/1.25];
sigma = 1;
Tol = 1e-4;
MaxIter = 500;
d_prod = prod(d);

[li_cp_compo, li_A_true] = Generate_CP_component (d,K,r);

error_cpca_recording = zeros(N,1);
error_ico_recording = zeros(N,1);

h = waitbar(0,'wait…');
for i= 1:N
    Tensor_X = Generate_CP_Tensor(d, T, r, w,li_cp_compo, sigma);
    %Tensor_X = Generate_CP_Tensor_K2(d, T, r, w,li_cp_compo, sigma);
    %Vec_X = tensorSeq_to_vecSeq_K2(Tensor_X);
    %S_T = (Vec_X * Vec_X')/T ; %there are very small numerical error between ST and reshape_Cov_T
   
    %Cov_T = spike_cov_tensor_K2(Tensor_X, T);
    %S_T = reshape(Cov_T, d_prod, d_prod);
    Cov_T = spike_cov_tensor(Tensor_X, T);
    S_T = reshape(Cov_T, d_prod, d_prod);

    [li_A_cpca, v_lambda_cpca] = CPCA (d, K, S_T, r);
    
    [err_cpca,~] = cp_estimate_error (li_A_true, li_A_cpca, r, K);

    error_cpca_recording(i) = err_cpca;

    [li_A_ico, v_lambda_ico, ~] = ICO (K, r,  Cov_T, li_A_cpca, Tol, MaxIter);
    
    [err_ico,~] = cp_estimate_error (li_A_true, li_A_ico, r, K);

    error_ico_recording(i) = err_ico;

    frac = i / N;
    waitbar(frac, h, sprintf('process：%d%%', round(100*frac)));
end

boxplot([log(error_cpca_recording(1:20)),log(error_ico_recording(1:20))]);