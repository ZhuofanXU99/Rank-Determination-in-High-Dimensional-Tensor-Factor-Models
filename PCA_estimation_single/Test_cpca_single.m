clear;
N = 100;
K = 6;

d= [20;20;20;20;20;20];

sigma = 1;
Tol = 1e-5;
MaxIter = 500;


w = [225; 225/1.1 ;225/1.25];
r =3;
[li_cp_compo, li_A_true] = Generate_CP_component (d,K,r);

Tensor_X = Generate_CP_Tensor_single(d, r, w,li_cp_compo, sigma);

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
                ten_uj = reshape(uj, S');
                ten_k_uj = permute(ten_uj, [idk, [1:idk-1, idk+1:length(S)]]);
                mat_k_uj = reshape(ten_k_uj, S(idk),dS/S(idk) );
            else
                idk = find(idxSc == k);
                uj = Vr(:,j);
                ten_uj = reshape(uj, Sc');
                ten_k_uj = permute(ten_uj, [idk, [1:idk-1, idk+1:length(Sc)]]);
                mat_k_uj = reshape(ten_k_uj, Sc(idk),dSc/Sc(idk) );
            end
            
            [sinvec_mat_k_uj, ~, ~] = svds(mat_k_uj,1);
            li_A_cpca{k}(:,j) = sinvec_mat_k_uj;
        end
    end
        
[err_cpca,~] = cp_estimate_error (li_A_true, li_A_cpca, r, K);