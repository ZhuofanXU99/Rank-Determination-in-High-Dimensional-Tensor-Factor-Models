function eps = Eps_by_GOE_simulation(m,T,alpha)
    ratio_seq = zeros(m,1);
    for i = 1:m
        disp(['Inside for GOE Now is  ', num2str(i), ' / ', num2str(m), ' iteration']);
        Z = randn(T);
        X = triu(Z) + triu(Z)'-diag(diag(triu(Z)));
        W = X/sqrt(T);
        eig_W = eig(W);
        ratio_seq(i) = eig_W(end-1)/eig_W(end);
    end
    ratio_seq_incre = sort(ratio_seq);
    malpha = ceil(m*alpha);
    eps = 1- ratio_seq_incre(malpha);
end