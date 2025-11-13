function [li_cp_compo_r, li_cp_mat] = Generate_CP_component_only_1_unitary(d,K,r)
    li_cp_mat = {};
    A_1 = generate_semi_unitary_matrix(d(1), r);
    li_cp_mat{1} = A_1;

    for k = 2:K
        A = randn(d(k), r);
        A_k = A./vecnorm(A, 2, 1);
        li_cp_mat{k} = A_k ;

    end
    
    li_cp_compo_r = {};
    for i = 1:r
        A_1 = cell2mat(li_cp_mat(1));
        a_i = A_1(:,i);
        for k = 2: K
            A_k =  cell2mat(li_cp_mat(k));
            a_i = tensorprod(a_i,A_k(:,i));
        end
        li_cp_compo_r{i} = squeeze(a_i);
    end


end