function eps = Eps_by_Wishart_simulation(m,d,T,alpha)
    ratio_seq = zeros(m,1);
    for i = 1:m
        disp(['Inside for Wishart Now is  ', num2str(i), ' / ', num2str(m), ' iteration']);
        X = randn(d,T);
        S = X*X'/T;
        eig_S = eig(S);
        ratio_seq(i) = eig_S(end-1)/eig_S(end);
    end
    ratio_seq_incre = sort(ratio_seq);
    malpha = ceil(m*alpha);
    eps = 1- ratio_seq_incre(malpha);
end