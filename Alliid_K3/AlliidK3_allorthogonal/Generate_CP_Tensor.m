function [TensorCP_seq] = Generate_CP_Tensor(d, T, r, w, li_cp_compo_r,sigma)
    K = length(d);
    dT = [d;T];
    f = randn(r,T);
    wf = diag(w)*f;

    Tensor_Noise = sigma * randn(dT');
    Tensor_CP_comp = zeros(dT');
    Tensor_X = zeros(dT');
    for t = 1:T
        temp = cell2mat(li_cp_compo_r(1)) * wf(1,t);
        for i = 2:r
            temp = temp + cell2mat(li_cp_compo_r(i)) * wf(i,t);
        end
        Tensor_CP_comp(:,:,:,t) = temp;
        Tensor_X(:,:,:,t) = Tensor_CP_comp(:,:,:,t)+ Tensor_Noise(:,:,:,t); %Note此时默认是K = 3，加上T为4阶
    end
    TensorCP_seq = Tensor_X;
end
