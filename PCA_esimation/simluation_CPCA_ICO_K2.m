function [error_cpca_recording, error_ico_recording] = simluation_CPCA_ICO_K2(N, K, T, d,  r, w, sigma, Tol, MaxIter)
    d_prod = prod(d);

    [li_cp_compo, li_A_true] = Generate_CP_component (d,K,r);
    %[li_cp_compo, li_A_true] = Generate_CP_component_nearorth (d,K,r,1/sqrt(10));

    error_cpca_recording = zeros(N,1);
    error_ico_recording = zeros(N,1);

    
    for i= 1:N
        success = false;
        while ~success
            try
                Tensor_X = Generate_CP_Tensor_K2(d, T, r, w,li_cp_compo, sigma);
                %Vec_X = tensorSeq_to_vecSeq_K2(Tensor_X);
                %S_T = (Vec_X * Vec_X')/T ; %there are very small numerical error between ST and reshape_Cov_T
                
                Cov_T = spike_cov_tensor_K2(Tensor_X, T);
                S_T = reshape(Cov_T, d_prod, d_prod);
                
                [li_A_cpca, v_lambda_cpca] = CPCA (d, K, S_T, r);
                err_cpca = cp_estimate_error_Frob (li_A_true, w,  li_A_cpca, v_lambda_cpca, r, K);
                %[err_cpca,~] = cp_estimate_error (li_A_true, li_A_cpca, r, K);
                
                error_cpca_recording(i) = err_cpca;
                
                [li_A_ico, v_lambda_ico, ~] = ICO (K, r,  Cov_T, li_A_cpca, Tol, MaxIter);
                err_ico = cp_estimate_error_Frob (li_A_true, w,  li_A_ico, v_lambda_ico, r, K);
                %[err_ico,~] = cp_estimate_error (li_A_true, li_A_ico, r, K);
                
                error_ico_recording(i) = err_ico;
                success = true;
            catch ME
                warning(' %d th bad matrix，retry：\n%s', i, ME.message);
            end

        end

    end


end