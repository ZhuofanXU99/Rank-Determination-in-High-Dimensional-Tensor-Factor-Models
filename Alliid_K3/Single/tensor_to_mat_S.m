function mat_X = tensor_to_mat_S (tensor_X,  S, Sc, idxS, idxSc)
    tensor_X_per = permute(tensor_X, [idxS, idxSc]) ;
    dS = prod(S);

    dSc = prod(Sc);

    mat_X = reshape(tensor_X_per, dS, dSc);

end