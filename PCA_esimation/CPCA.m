function [li_A_cpca, v_lambda_cpca] = CPCA (d, K, S_T, r)
    d_prod = prod(d);
    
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
end