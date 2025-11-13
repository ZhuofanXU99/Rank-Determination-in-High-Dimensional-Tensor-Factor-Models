function [Cov_T] = spike_cov_tensor(Tensor_seq, T)
    Cov_T = tensorprod(Tensor_seq(:,:,:,1), Tensor_seq(:,:,:,1));
    for t = 2:T
        Cov_T = Cov_T + tensorprod(Tensor_seq(:,:,:,t), Tensor_seq(:,:,:,t));
    end
    Cov_T = Cov_T / T;
end