function [w, A_set] = RTPM_init (X, r_init, MaxIter1, MaxIter2)
    d = size(X);
    K = length(d); 

    A_cell_recording = {};
    Find_best_tau_recording = zeros(MaxIter1,1);
    w = zeros(r_init,1);
    A_set = {};

    for k = 1: K
        A_set{k} = zeros(d(k),r_init);

    end

    for r = 1:r_init
        for tau = 1: MaxIter1
            disp(['Outside Now is  ', num2str(tau), ' / ', num2str(MaxIter1), ' iteration']);
            A_cell_recording{tau} = {};
            for k = 1:K
                temp_k = randn(d(k),1);
                A_cell_recording{tau}{k} = temp_k/norm(temp_k);
            end
            for t = 1: MaxIter2
                disp(['Inside Now is  ', num2str(t), ' / ', num2str(MaxIter2), ' iteration']);
                for k = 1: K
                    if k == 1
                        TenA_without_k = A_cell_recording{tau}{2};
                        for l = 3:K
                            TenA_without_k = squeeze(tensorprod(TenA_without_k, A_cell_recording{tau}{l}));
                        end

                    else
                        TenA_without_k = A_cell_recording{tau}{1};
                        for l = 2:K
                            if l ~= k
                                TenA_without_k = squeeze(tensorprod(TenA_without_k, A_cell_recording{tau}{l}));
                            end
                        end
                    end
                    a_rk_t = squeeze(tensorprod(X, TenA_without_k, [1:k-1, k+1:K], 1:K-1));
                    A_cell_recording{tau}{k} = a_rk_t / norm(a_rk_t);
                end
            end
            arK_tau = A_cell_recording{tau}{1};
            for k = 2:K
                arK_tau = squeeze(tensorprod(arK_tau, A_cell_recording{tau}{k}));
            end
            Find_best_tau_recording(tau) = tensorprod(X, arK_tau, 'all');
        end
        [max_inner, max_tau] = max(Find_best_tau_recording);

        for k = 1:K
            A_set{k}(:,r) = A_cell_recording{max_tau}{k};
        end
        
        for t = 1:MaxIter2
            disp(['2nd Inside Now is  ', num2str(t), ' / ', num2str(MaxIter2), ' iteration']);
            for k = 1: K
                if k == 1
                    TenA_without_k = A_set{2}(:,r);
                    for l = 3:K
                        TenA_without_k = squeeze(tensorprod(TenA_without_k, A_set{l}(:,r)));
                    end

                else
                    TenA_without_k = A_set{1}(:,r);
                    for l = 2:K
                        if l ~= k
                            TenA_without_k = squeeze(tensorprod(TenA_without_k, A_set{l}(:,r)));
                        end
                    end
                end
                a_rk_t = squeeze(tensorprod(X, TenA_without_k, [1:k-1, k+1:K], 1:K-1));
                A_set{k}(:,r) = a_rk_t / norm(a_rk_t);
            end
        end
        
        arK = A_set{1}(:,r);
        for k = 2:K
            arK = squeeze(tensorprod(arK, A_set{K}(:,r)));
        end
        w(r) = tensorprod(X, arK, 'all');

        X = X - w(r) * arK;
    end





end