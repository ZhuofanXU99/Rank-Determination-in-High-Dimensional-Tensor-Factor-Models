clear;
N = 100;
K = 2;
T = 400;
d= [20;20];
r= 3;
w = [3; 3/1.1 ;3/1.25];
sigma = 0.1;
Tol = 1e-3;
MaxIter = 500;
d_prod = prod(d);

[li_cp_compo, li_A_true] = Generate_CP_component (d,K,r);


Tensor_X = Generate_CP_Tensor_K2(d, T, r, w,li_cp_compo, sigma);
%Vec_X = tensorSeq_to_vecSeq_K2(Tensor_X);
%S_T = (Vec_X * Vec_X')/T ;

Cov_T = spike_cov_tensor_K2(Tensor_X, T);
S_T = reshape(Cov_T, d_prod, d_prod);
%check = S_T == reshape(Cov_T, d_prod, d_prod);

[eig_vec, eig_val] = eig(S_T);
    v_eig_cpca = diag(eig_val);
    [~, eig_idx] = sort(v_eig_cpca, 'descend');

    v_lambda_cpca = v_eig_cpca(eig_idx(1:r));

    eig_vec_top_r = eig_vec(:,eig_idx(1:r));
    
    li_A_cpca = {};
    
    for k = 1:K
        li_A_cpca{k} = zeros(d(k), r);
    end

    for j = 1:r
        uj = eig_vec_top_r(:,j);
        ten_uj = reshape(uj, d');
        for k = 1:K
            ten_k_uj = permute(ten_uj, [k, [1:k-1, k+1:K]]);
            mat_k_uj = reshape(ten_k_uj, d(k),d_prod/d(k) );
            [sinvec_mat_k_uj, ~, ~] = svds(mat_k_uj,1);
            li_A_cpca{k}(:,j) = sinvec_mat_k_uj;
        end
    end

    [err_cpca,~] = cp_estimate_error (li_A_true, li_A_cpca, r, K);