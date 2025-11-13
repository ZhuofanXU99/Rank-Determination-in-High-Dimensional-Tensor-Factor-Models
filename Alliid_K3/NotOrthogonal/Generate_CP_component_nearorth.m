function [li_cp_compo_r, li_semi_unitary] = Generate_CP_component_nearorth (d, K, r, eps)
    li_semi_unitary = {};
    for k = 1:K
        A_k = generate_semi_unitary_matrix(d(k), r);
        A_knew = angle_semi_orthogonal_adjust (A_k, eps);
        li_semi_unitary{k} = A_knew;
    end

    li_cp_compo_r = {};
    for i = 1:r
        A_1 = li_semi_unitary{1};
        a_i = A_1(:,i);
        for k = 2: K
            A_k =  li_semi_unitary{k};
            a_i = tensorprod(a_i,A_k(:,i));
        end
        li_cp_compo_r{i} = squeeze(a_i);
    end

end