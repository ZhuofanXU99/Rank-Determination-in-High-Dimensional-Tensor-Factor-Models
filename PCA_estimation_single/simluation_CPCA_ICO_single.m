function [error_cpca_recording, error_ico_recording] = simluation_CPCA_ICO_single(N, K, d,  r, w, sigma, Tol, MaxIter)
    d_prod = prod(d);

    %[li_cp_compo, li_A_true] = Generate_CP_component (d,K,r);
    [li_cp_compo, li_A_true] = Generate_CP_component_nearorth (d,K,r,0.1^(1/3));
    
    error_cpca_recording = zeros(N,1);
    error_ico_recording = zeros(N,1);
    h = waitbar(0,'wait…');
    
    for i= 1:N
        success = false;
        while ~success
            try
                Tensor_X = Generate_CP_Tensor_single(d, r, w,li_cp_compo, sigma);

                [li_A_cpca, v_lambda_cpca] = CPCA_single (d, K, Tensor_X, r);

                [err_cpca,~] = cp_estimate_error (li_A_true, li_A_cpca, r, K);
                %err_cpca = cp_estimate_error_Frob_single (li_A_true, w,  li_A_cpca, v_lambda_cpca, r, K);

                error_cpca_recording(i) = err_cpca;

                [li_A_ico, v_lambda_ico, ~] = ICO_single (K, r,  Tensor_X, li_A_cpca, Tol, MaxIter);

                [err_ico,~] = cp_estimate_error (li_A_true, li_A_ico, r, K);
                %err_ico = cp_estimate_error_Frob_single (li_A_true, w,  li_A_ico, v_lambda_ico, r, K);
                error_ico_recording(i) = err_ico;

                success = true;
            catch ME
                warning(' %d th bad matrix，retry：\n%s', i, ME.message);
            end

        end
        frac = i / N;
        waitbar(frac, h, sprintf('process：%d%%', round(100*frac)));
    end
    
    
end