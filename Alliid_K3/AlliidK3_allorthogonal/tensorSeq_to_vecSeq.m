function vec_seq = tensorSeq_to_vecSeq(Tensor_seq)
    size_summary = size(Tensor_seq);
    
    d_seq = size_summary(1:end-1);
    T = size_summary(end);
    
    d = prod(d_seq);
    vec_seq = zeros(d,T);

    for t = 1:T
        vec_seq(:,t) = reshape(Tensor_seq(:,:,:,t), d,1); %Note此时默认Tensor_seq是K = 3，加上T为4阶
    end
end