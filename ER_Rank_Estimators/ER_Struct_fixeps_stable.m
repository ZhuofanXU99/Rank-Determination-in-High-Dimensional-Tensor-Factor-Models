function [r_hat, eig_ratio_seq] =  ER_Struct_fixeps_stable(eig, epsilon,R)
    eig = sort(eig, 'descend');
    eig = eig(1:R+1);
    eig_plus = [eig(2:end);eig(end)]; %可以只选前R个rank，有改进之处。

    eig_ratio_seq = eig_plus ./ eig;
    eig_ratio_seq = eig_ratio_seq(1:end-1);

    eig_ratio_seq_compare = eig_ratio_seq > 1 - epsilon;

    possible_r_hat = find(eig_ratio_seq_compare > 0, 6) -1;
    possible_r_hat_plus = [possible_r_hat(2:end); possible_r_hat(end)];

    diff_r_hat = possible_r_hat_plus - possible_r_hat;
    r_hat_index = find(diff_r_hat == 1, 1);
    r_hat = possible_r_hat(r_hat_index);
end