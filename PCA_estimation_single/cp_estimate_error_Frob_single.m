function [err] = cp_estimate_error_Frob_single (li_A_true, w,  li_A_estimate, v_lambda, r, K)
    r_true = length(w);
    True_sig = 0;
    Esimate_sig = 0;
    
    for i = 1:r_true
        ten_ai = li_A_true{1}(:,i) ;
        for k = 2:K
            ten_ai = squeeze(tensorprod(ten_ai, li_A_true{k}(:,i)));
        end
        True_sig = True_sig + w(i) * ten_ai;
    end
    

    for i = 1:r
        ten_ai = li_A_estimate{1}(:,i) ;
        for k = 2:K
            ten_ai = squeeze(tensorprod(ten_ai, li_A_estimate{k}(:,i)));
        end
        Esimate_sig = Esimate_sig + v_lambda(i) * ten_ai;
    end


    err = norm(True_sig(:) - Esimate_sig(:),2);

end