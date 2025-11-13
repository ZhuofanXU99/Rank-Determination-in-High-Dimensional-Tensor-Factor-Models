function [li_A_ico, v_lambda_ico, li_B_compo, li_B_ico, ajk_spectral_norm_recording ] = ICO (K, r, Cov_T, li_A_cpca, Tol, MaxIter)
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
        B_1 =li_B_ico{1};
        b_j = B_1(:,j);
        for k = 2: K
            B_k =  li_B_ico{k};
            b_j = tensorprod(b_j,B_k(:,j));
        end
        li_B_compo{j} = squeeze(b_j);
        b_2j = squeeze(tensorprod(b_j, b_j));
        v_lambda_ico(j) = tensorprod(Cov_T,b_2j, 'all');
    end

end