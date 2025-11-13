function [r_cp_trel1, w, A_set, S_record] = TREL1_single (T, M, Mc, lambda, r_init, MaxIter, Tol, init_method)
    
    % Initialization -------------------------
    d = size(T);
    K = length(d);
    Khalf = K/2;
    dhalf = d(1:K/2);
    dhalf_prod = prod(dhalf);
    
    Z = zeros(d);
    X = T.* M;
    S_record = zeros(MaxIter, r_init);
    if init_method == "RTPM"
        [w, A_set] = RTPM_init(X, r_init, MaxIter/2, MaxIter/2);
    elseif init_method == "CPCA"
        S_T = reshape(X, dhalf_prod, dhalf_prod);
        [A_set, w] = CPCA(dhalf', Khalf, S_T,  r_init);
        for k = 1:Khalf
            A_set{Khalf+k} = A_set{k};
        end
    elseif init_method == "CPCA_single"
        [A_set, w] = CPCA_single(d', K, X,  r_init);

    else
        [~,A_set] = Generate_CP_component (d,K,r_init);
        w = 5 + randn(r_init,1);
    end
        
    disp("initialization is over");
    for j = 1:MaxIter
        disp(['Outside Now is  ', num2str(j), ' / ', num2str(MaxIter), ' iteration']);
        Xr = X;
        w_pre = w;
        
        for r = 1:r_init
            disp(['Inside Now is  ', num2str(r), ' / ', num2str(r_init), ' iteration']);
            if w(r) ~= 0
                all1_r_1 = ones(r-1,1);

                for k = 1:K
                    if k ==1
                        a_rk_1 = A_set{2}(:,r);
                        for l = 3:K
                            a_rk_1 = squeeze(tensorprod(a_rk_1, A_set{l}(:,r) ));
                        end
                    else
                        a_rk_1 = A_set{1}(:,r);
                        for l = 2:K
                            if l~= k
                                a_rk_1 = squeeze(tensorprod(a_rk_1, A_set{l}(:,r) ));
                            end
                        end
                    end
                    a_rk_1 = squeeze(tensorprod(X, a_rk_1, [1:k-1, k+1:K], 1:K-1)) / w(r);
                    if r == 1
                        a_rk = a_rk_1;
                    else
                        A_k_1tor_1 = A_set{k}(:,1:r-1);
                        a_rk_2 = A_k_1tor_1 * diag(A_k_1tor_1'* a_rk_1) * all1_r_1 ;
                        a_rk = a_rk_1 - a_rk_2;
                    end
                    a_rk = a_rk/ norm(a_rk);
                    A_set{k}(:,r) = a_rk;
                end
                
                ar_K = A_set{1}(:,r);
                for k = 2:K
                    ar_K = squeeze(tensorprod(ar_K, A_set{k}(:,r) ));
                end
                S = tensorprod(Xr, ar_K, 'all');
                S_record(j,r) = S;

                if S > lambda
                    w(r) = S - lambda;
                elseif S < - lambda
                    w(r) = S + lambda;
                else
                    w(r) = 0;
                end
            end
            Xr = Xr - w(r) * ar_K;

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