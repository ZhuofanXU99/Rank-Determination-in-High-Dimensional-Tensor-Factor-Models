function [li_A_cpca, v_lambda_cpca] = CPCA_single (d, K, Tensor_X, r)
    d_prod = prod(d);

    [S , Sc, idxS, idxSc] = obtain_balanced_S (d,1e-3);
    dS = prod(S);
    dSc = prod(Sc);
    
    Mat_X_S =  tensor_to_mat_S (Tensor_X,  S, Sc, idxS, idxSc);

    [Ur, Sr, Vr] = svds(Mat_X_S, r, 'largest');
    v_lambda_cpca = diag(Sr);
    
    li_A_cpca = {};
    
    for k = 1:K
        li_A_cpca{k} = zeros(d(k), r);
    end
    
    for j = 1:r
        for k = 1: K
            if ismember(k, idxS)
                idk = find(idxS == k);
                uj = Ur(:,j);
                if length(S)~=1
                    ten_uj = reshape(uj, S');
                    ten_k_uj = permute(ten_uj, [idk, [1:idk-1, idk+1:length(S)]]);
                    mat_k_uj = reshape(ten_k_uj, S(idk),dS/S(idk) );
                else
                    mat_k_uj =uj;
                end
            else
                idk = find(idxSc == k);
                uj = Vr(:,j);
                if length(Sc)~=1
                    ten_uj = reshape(uj, Sc');
                    ten_k_uj = permute(ten_uj, [idk, [1:idk-1, idk+1:length(Sc)]]);
                    mat_k_uj = reshape(ten_k_uj, Sc(idk),dSc/Sc(idk) );
                else
                    mat_k_uj =uj;
                end
                
            end
            
            [sinvec_mat_k_uj, ~, ~] = svds(mat_k_uj,1);
            li_A_cpca{k}(:,j) = sinvec_mat_k_uj;
        end
    end
end