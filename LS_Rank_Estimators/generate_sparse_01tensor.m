function [M, Mc] =  generate_sparse_01tensor(d, T, p)
    dT = [d;T];
    d_prod = prod(dT);

    num_zero = round(p * d_prod);

    vec_all1 = ones(d_prod,1);
    idx_0 = randperm(d_prod, num_zero);
    vec_all1(idx_0) = 0;
    M = reshape(vec_all1, dT');
    Mc = ones(dT') - M;
end