clear;
clc;

d = [20;20;20];
K = length(d);
T = 400;
w =  [7, 5, 3];
r = 3;
d_prod = prod(d);
sigma = 1;
Tol = 1e-4;
MaxIter = 250;
N = 100;

[li_cp_compo, li_A_true] = Generate_CP_component (d,K,r);


m = 100;
alpha = 0.005;
r_init = 10;
epsilon = Eps_by_Wishart_simulation(m,d_prod,T,alpha);

lambda = 10;
init_method = 'CPCA';
dcov = [d;d];
[M, Mc] =  generate_sparse_01tensor(dcov, [], 0.5);


r_ER_recording = zeros(N,1); 
r_ER_time_recording = zeros(N,1);

r_CPCA_recording = zeros(N,1); 
r_CPCA_time_recording = zeros(N,1);

r_ICO_recording = zeros(N,1); 
r_ICO_time_recording = zeros(N,1);

r_TREL_recording = zeros(N,1); 
r_TREL_time_recording = zeros(N,1);


for i = 1:N
    disp(['Now is  ', num2str(i), ' / ', num2str(N), ' iteration']);

    Tensor_X = Generate_CP_Tensor(d, T, r, w,li_cp_compo, sigma);
    Cov_T = spike_cov_tensor(Tensor_X, T);
    S_T = reshape(Cov_T, d_prod, d_prod);
    
    tic;
    eig_S = eig(S_T);
    [r_ER, ~] =  ER_Struct_fixeps(eig_S, epsilon,r_init);
    r_ER_time_recording(i) = toc;
    r_ER_recording(i) = r_ER;

    [r_cpca, r_ico, time_cpca, time_ico] = rank_cpca_ico(d, K, w, r_init, li_A_true, Cov_T, S_T, Tol, MaxIter);
    r_CPCA_recording(i) = r_cpca;
    r_CPCA_time_recording(i) = time_cpca;
    r_ICO_recording(i) = r_ico;
    r_ICO_time_recording(i) = time_ico;
    
    tic;
    [r_cp_trel1, ~] = TREL1_single (Cov_T, M, Mc, lambda, r_init, MaxIter/2, Tol, init_method);
    r_TREL_time_recording(i) = toc;
    r_TREL_recording(i) = r_cp_trel1;
    
    
end

T_ER = tabulate(r_ER_recording);

T_CPCA = tabulate(r_CPCA_recording);

T_ICO = tabulate(r_ICO_recording);

T_TREL = tabulate(r_TREL_recording);

mean_time_seq = zeros(4,1);
mean_time_seq(1) = mean(r_ER_time_recording);
mean_time_seq(2) = mean(r_CPCA_time_recording);
mean_time_seq(3) = mean(r_ICO_time_recording);
mean_time_seq(4) = mean(r_TREL_time_recording);