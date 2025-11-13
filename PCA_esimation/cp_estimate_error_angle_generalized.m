function [max_diff_norm, ajk_spectral_norm_recording] = cp_estimate_error_angle_generalized (li_A_true, li_A_estimate, r, r_true, K) 
    
    if r <= r_true
        ajk_spectral_norm_recording = zeros(r_true,K);
    else
        ajk_spectral_norm_recording = zeros(r,K);
    end
    
    
    for k = 1:K
        if r < r_true
            for j = 1:r_true
                if j <= r
                    diff_rank1_mat = li_A_estimate{k}(:,j) *li_A_estimate{k}(:,j)' - li_A_true{k}(:,j) *li_A_true{k}(:,j)';

                else
                    diff_rank1_mat = li_A_true{k}(:,j) *li_A_true{k}(:,j)';

                end

                ajk_spectral_norm_recording(j,k) = norm(diff_rank1_mat,2);
            end


        elseif r == r_true
            for j = 1:r
                diff_rank1_mat = li_A_estimate{k}(:,j) *li_A_estimate{k}(:,j)' - li_A_true{k}(:,j) *li_A_true{k}(:,j)';
                ajk_spectral_norm_recording(j,k) = norm(diff_rank1_mat,2);
            end
            
        else
            for j = 1:r
                if j <= r_true
                    diff_rank1_mat = li_A_estimate{k}(:,j) *li_A_estimate{k}(:,j)' - li_A_true{k}(:,j) *li_A_true{k}(:,j)';

                else
                     diff_rank1_mat =  li_A_estimate{k}(:,j) *li_A_estimate{k}(:,j)';

                end

                ajk_spectral_norm_recording(j,k) = norm(diff_rank1_mat,2);
            end

        end

    end
    

    max_diff_norm = max(ajk_spectral_norm_recording(:));
    
end