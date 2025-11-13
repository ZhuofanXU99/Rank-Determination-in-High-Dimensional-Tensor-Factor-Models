clear;
clc;

d = [20;20;20];
K = length(d);
T = 400;
lambda = 10;
r_init = 10;
MaxIter = 500;
Tol = 1e-5;
init_method = 'CPCA';
r = 3;
w = [9,7,5];
sigma = 1;


[li_cp_compo_r,li_semi_unitary] = Generate_CP_component (d,K,r);
Tensor_X = Generate_CP_Tensor(d,T,r,w, li_cp_compo_r, sigma);

Cov_T = spike_cov_tensor(Tensor_X, T);

dcov = size(Cov_T)';

[M, Mc] =  generate_sparse_01tensor(dcov, [], 0.5);

[r_cp_trel1, w, A_set, S_record] = TREL1_single (Cov_T, M, Mc, lambda, r_init, MaxIter/2, Tol, init_method);


