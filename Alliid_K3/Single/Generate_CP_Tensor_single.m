function [TensorCP] = Generate_CP_Tensor_single (d, r, w, li_cp_compo_r ,sigma)
    %K = length(d);
    %f = randn(r,1);
    %wf = w.*f;
    wf = w;


    Tensor_Noise = sigma * randn(d');

    Tensor_CP_comp = cell2mat(li_cp_compo_r(1)) * wf(1);
    for i = 2:r
        Tensor_CP_comp = Tensor_CP_comp + cell2mat(li_cp_compo_r(i)) * wf(i);
    end
    TensorCP = Tensor_CP_comp + Tensor_Noise;

end