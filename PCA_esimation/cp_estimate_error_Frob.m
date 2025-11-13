function [err] = cp_estimate_error_Frob (li_A_true, w,  li_A_estimate, v_lambda, r, K)
    r_true = length(w);
    True_cov_T_sig = 0;
    Esimate_cov_T = 0;
    
    for i = 1:r_true
        ten_ai = li_A_true{1}(:,i) ;
        for k = 2:K
            ten_ai = squeeze(tensorprod(ten_ai, li_A_true{k}(:,i)));
        end
        True_cov_T_sig = True_cov_T_sig + w(i)^2 * tensorprod(ten_ai,ten_ai);
    end
    

    for i = 1:r
        ten_ai = li_A_estimate{1}(:,i) ;
        for k = 2:K
            ten_ai = squeeze(tensorprod(ten_ai, li_A_estimate{k}(:,i)));
        end
        Esimate_cov_T = Esimate_cov_T + v_lambda(i) * tensorprod(ten_ai,ten_ai);
    end


    err = norm(True_cov_T_sig(:) - Esimate_cov_T(:),2);

end