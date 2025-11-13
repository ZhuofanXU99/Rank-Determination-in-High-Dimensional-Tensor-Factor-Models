function [max_diff_norm, ajk_spectral_norm_recording] = cp_estimate_error (li_A_true, li_A_estimate, r, K) % This error measure only works when rank r is known
    ajk_spectral_norm_recording = zeros(r,K);

    for k = 1:K
        for j = 1:r
            diff_rank1_mat = li_A_estimate{k}(:,j) *li_A_estimate{k}(:,j)' - li_A_true{k}(:,j) *li_A_true{k}(:,j)';
            ajk_spectral_norm_recording(j,k) = norm(diff_rank1_mat,2);
        end
    end
    max_diff_norm = max(ajk_spectral_norm_recording(:));
end