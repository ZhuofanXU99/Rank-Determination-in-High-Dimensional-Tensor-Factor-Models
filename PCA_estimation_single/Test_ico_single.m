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

[li_A_cpca, v_lambda_cpca] = CPCA_single (d, K, Tensor_X, r);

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
                T_jk = squeeze(tensorprod(Tensor_X, Ten_B_wihtoutk_Kk,[1:k-1, k+1:K], 1:K-1));
                ajk_m = T_jk/norm(T_jk);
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
        B_1 =li_B_ico{1};
        b_j = B_1(:,j);
        for k = 2: K
            B_k =  li_B_ico{k};
            b_j = tensorprod(b_j,B_k(:,j));
        end
        li_B_compo{j} = squeeze(b_j);
        v_lambda_ico(j) = tensorprod(Tensor_X,li_B_compo{j}, 'all');
    end

 [err_ico,~] = cp_estimate_error (li_A_true, li_A_ico, r, K);