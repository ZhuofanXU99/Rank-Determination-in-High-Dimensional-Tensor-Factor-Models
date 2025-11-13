function [S , Sc, idxS, idxSc] = obtain_balanced_S (d,delta)
    K = numel(d);
    w = log(d);
    W = sum(w);
    
    q = round(w / delta);
    Q = sum(q);
    

    dp = false(1, Q+1);
    dp(1) = true;   

    pick = zeros(K, Q+1, 'logical');
    
    offset = 1;
    for i = 1:K
        for z = Q:-1:q(i)
            if dp(z - q(i) + offset) && ~dp(z + offset)
                dp(z + offset) = true;
                pick(i, z + offset) = true;
            end
        end
    end
    

    half = round(Q/2);
    idxs = find(dp);
    [~, id] = min(abs((idxs-1) - half));
    best_z = idxs(id) - 1;
    

    Sidx = false(1, K);
    z = best_z;
    for i = K:-1:1
        if pick(i, z + offset)
            Sidx(i) = true;
            z = z - q(i);
        end
    end
    

    S  = d(Sidx);
    Sc = d(~Sidx);
    idxS  = find(Sidx);    
    idxSc = find(~Sidx);
    if sum(log(S)) > sum(log(Sc))
        tmp = S; 
        tmpidx = idxS;
        S = Sc; 
        Sc = tmp;
        idxS = idxSc;
        idxSc = tmpidx;
    end

end

