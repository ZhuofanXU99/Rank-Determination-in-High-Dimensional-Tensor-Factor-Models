function [r_cpca, r_ico, time_cpca, time_ico] = rank_cpca_ico_single(d, K, w, r_init, li_A_true, Tensor_X, Tol, MaxIter)
    v_r_init = 1:r_init;
    nr = length(v_r_init);

    Froberr_cpca_recording = zeros(1,nr);
    Froberr_ico_recording = zeros(1,nr);

    time_cpca_seq = zeros(nr,1);
    time_ico_seq = zeros(nr,1);

    for j = 1:nr 
        tic;
        [li_A_cpca, v_lambda_cpca] = CPCA_single (d, K, Tensor_X, v_r_init(j));
        Froberr_cpca_recording(j) = cp_estimate_error_Frob_single (li_A_true, w, li_A_cpca,  v_lambda_cpca, v_r_init(j), K);
        time_cpca_seq(j) = toc;
        
        tic;
        [li_A_ico, v_lambda_ico, ~] = ICO_single (K, v_r_init(j), Tensor_X, li_A_cpca, Tol, MaxIter);
        Froberr_ico_recording(j)= cp_estimate_error_Frob_single (li_A_true, w, li_A_ico, v_lambda_ico, v_r_init(j), K);
        time_ico_seq(j) = toc;

    end
    
    tic;
    [~,r_cpca] = min(Froberr_cpca_recording);
    time_cpca = toc + sum(time_cpca_seq);
    
    tic;
    [~,r_ico] = min(Froberr_ico_recording);
    time_ico = time_cpca + toc + sum(time_ico_seq);

end