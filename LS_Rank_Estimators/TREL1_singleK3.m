function [r_cp_trel1, w, A_set, S_record] = TREL1_singleK3 (T, M, Mc, lambda, r_init, MaxIter, Tol, init_method)
    
    % Initialization -------------------------
    d = size(T);
    K = length(d);
    
    Z = zeros(d);
    X = T.* M;
    S_record = zeros(MaxIter, r_init);
    if init_method == "RTPM"
        [w, A_set] = RTPM_initK3 (X, r_init, MaxIter/2, MaxIter/2);
    else
        [~,A_set] = Generate_CP_component (d,K,r_init);
        w = 5 + randn(r_init,1);
    end
    for j = 1:MaxIter
        disp(['Outside Now is  ', num2str(j), ' / ', num2str(MaxIter), ' iteration']);
        Xr = X;
        w_pre = w;
        for r = 1:r_init
            disp(['Inside Now is  ', num2str(r), ' / ', num2str(r_init), ' iteration']);
            if w(r) ~= 0
                all1_r_1 = ones(r-1,1);
                % Update a1-----------------------------
                a_r1_1 = squeeze(tensorprod(tensorprod(Xr, A_set{2}(:,r), 2,1), A_set{3}(:,r), 2,1)) / w(r);
                if r ==1 
                    a_r1 = a_r1_1;
                else
                    A_1_1tor_1 = A_set{1}(:,1:r-1);
                    a_r1_2 = A_1_1tor_1 * diag(A_1_1tor_1'* a_r1_1) * all1_r_1 ;
                    a_r1 = a_r1_1 - a_r1_2;
                end
                a_r1 = a_r1/ norm(a_r1);
                A_set{1}(:,r) = a_r1;

                % Update a2--------------------------
                a_r2_1 = squeeze(tensorprod(tensorprod(Xr, A_set{1}(:,r), 1,1), A_set{3}(:,r), 2,1)) / w(r);
                if r == 1
                    a_r2 = a_r2_1;
                else
                   A_2_1tor_1 = A_set{2}(:,1:r-1); 
                   a_r2_2 = A_2_1tor_1 * diag(A_2_1tor_1'* a_r2_1) * all1_r_1 ;
                   a_r2 = a_r2_1 - a_r2_2;
                end
                a_r2 = a_r2/ norm(a_r2);
                A_set{2}(:,r) = a_r2;

                % Update a3--------------------------
                a_r3_1 = squeeze(tensorprod(tensorprod(Xr, A_set{1}(:,r), 1,1), A_set{2}(:,r), 1,1)) / w(r);
                if r == 1
                    a_r3 = a_r3_1;
                else
                   A_3_1tor_1 = A_set{3}(:,1:r-1); 
                   a_r3_2 = A_3_1tor_1 * diag(A_3_1tor_1'* a_r3_1) * all1_r_1 ;
                   a_r3 = a_r3_1 - a_r3_2;
                end
                a_r3 = a_r3/ norm(a_r3);
                A_set{3}(:,r) = a_r3;
                
                % Update w--------------------------
                a123 = squeeze(tensorprod(tensorprod(a_r1, a_r2),a_r3)); % squeeze is important to ensure no order with 1 dimension.
                S = tensorprod(Xr, a123, 'all');
                S_record(j,r) = S;
                
                if S > lambda
                    w(r) = S - lambda;
                elseif S < - lambda
                    w(r) = S + lamdba;
                else
                    w(r) = 0;
                end
            end
            % Update Xr--------------------------
            Xr = Xr - w(r) * a123;
        end
        Z = X - Xr;
        X = X.* M + Z.* Mc;
        if norm(w - w_pre)/ norm(w) < Tol
            break;
        else
            continue;
        end
    end
    r_cp_trel1 = nnz(w);
end