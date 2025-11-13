clear;
N = 100;
%K =3;%
 K = 2;
T = 400;% T = 200;
%d = [20;20;20];
d= [20;20];
r= 3;
%w = [14, 14/1.1, 14/1.25] ; 
w = [3; 3/1.1 ;3/1.25];
sigma = 1;
Tol = 1e-4;
MaxIter = 500;
d_prod = prod(d);

[li_cp_compo, li_A_true] = Generate_CP_component_nearorth (d,K,r, 1/ sqrt(10));

     Tensor_X = Generate_CP_Tensor_K2(d, T, r, w,li_cp_compo, sigma);
    % Vec_X = tensorSeq_to_vecSeq_K2(Tensor_X);
    % S_T = (Vec_X * Vec_X')/T ; %there are very small numerical error between ST and reshape_Cov_T
    % 
     Cov_T = spike_cov_tensor_K2(Tensor_X, T);
    S_T = reshape(Cov_T, d_prod, d_prod);

%Tensor_X = Generate_CP_Tensor(d, T, r, w,li_cp_compo, sigma);
%Cov_T = spike_cov_tensor(Tensor_X, T);
%S_T = reshape(Cov_T, d_prod, d_prod);


    [li_A_cpca, v_lambda_cpca] = CPCA (d, K, S_T, r);
    
    [err_cpca,~] = cp_estimate_error (li_A_true, li_A_cpca, r, K);

    li_A_ico_0 = li_A_cpca;
    li_A_ico_1 = li_A_cpca;
    v_lambda_ico = zeros(r,1);

    li_B_ico = {};
    for k = 1:K
        Ak = li_A_ico_0{k};
        li_B_ico{k} = Ak / (Ak'*Ak);
    end
    
    ajk_spectral_norm_recording = zeros(r,K);


    for m = 1: MaxIter
        for k = 1:K
            for j = 1:r
                if k == 1
                    Ten_B_wihtoutk_Kk = li_B_ico{2}(:,j);
                    for l = 3:K
                        Ten_B_wihtoutk_Kk = squeeze(tensorprod(Ten_B_wihtoutk_Kk, li_B_ico{l}(:,j)));
                    end
                else
                    Ten_B_wihtoutk_Kk = li_B_ico{1}(:,j);
                    for l = 2:K
                        if l ~= k
                            Ten_B_wihtoutk_Kk = squeeze(tensorprod(Ten_B_wihtoutk_Kk, li_B_ico{l}(:,j)));
                        end
                    end
                end
                Ten_B2_wihtoutk_Kk = squeeze(tensorprod(Ten_B_wihtoutk_Kk,Ten_B_wihtoutk_Kk));
                ST_jk = squeeze(tensorprod(Cov_T, Ten_B2_wihtoutk_Kk, [1:k-1, k+1:K, K+1:K+k-1, K+k+1:2*K], 1:2*K-2));
                
                [ajk_m,~] = eigs(ST_jk,1,'largestabs');
                li_A_ico_1{k}(:,j) = ajk_m;
                
                diff_rank1_mat = li_A_ico_1{k}(:,j) *li_A_ico_1{k}(:,j)' - li_A_ico_0{k}(:,j) *li_A_ico_0{k}(:,j)';

                ajk_spectral_norm_recording(j,k) = norm(diff_rank1_mat,2);
            end
            Ak_New = li_A_ico_1{k};
            li_B_ico{k} = Ak_New / (Ak_New' * Ak_New);
        end
        
        max_diff_norm = max(ajk_spectral_norm_recording(:));

        if max_diff_norm < Tol
            break;
        else
            li_A_ico_0 = li_A_ico_1;
        end

    end
    li_A_ico = li_A_ico_1;
    li_B_compo = {};
    for j = 1:r
        B_1 = cell2mat(li_B_ico(1));
        b_j = B_1(:,j);
        for k = 2: K
            B_k =  cell2mat(li_B_ico(k));
            b_j = tensorprod(b_j,B_k(:,j));
        end
        li_B_compo{j} = squeeze(b_j);
        b_2j = squeeze(tensorprod(b_j, b_j));
        v_lambda_ico(j) = tensorprod(Cov_T,b_2j, 'all');
    end


     [err_ico,~] = cp_estimate_error (li_A_true, li_A_ico, r, K);

