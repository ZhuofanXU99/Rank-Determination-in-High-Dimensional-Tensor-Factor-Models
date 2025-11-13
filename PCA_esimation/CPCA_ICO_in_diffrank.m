clear;
N = 100;
K = 3;
T = 800; % T = 400;
d= [20;20;20];
w =  [7, 5, 3]; %[9, 7, 5]; %
r = 3;

v_r_init = 1:6;
nr = length(v_r_init);
sigma = 1;
Tol = 1e-4;
MaxIter = 500;
d_prod = prod(d);

[li_cp_compo, li_A_true] = Generate_CP_component (d,K,r);


Froberr_cpca_recording = zeros(N,nr);
Froberr_ico_recording = zeros(N,nr);

Angleerr_cpca_recording = zeros(N,nr);
Angleerr_ico_recording = zeros(N,nr);


h = waitbar(0,'wait…');

for i = 1:N
    Tensor_X = Generate_CP_Tensor(d, T, r, w, li_cp_compo, sigma);
    Cov_T = spike_cov_tensor(Tensor_X, T);
    S_T = reshape(Cov_T, d_prod, d_prod);

    for j = 1:nr 
        [li_A_cpca, v_lambda_cpca] = CPCA (d, K, S_T, v_r_init(j));
        Froberr_cpca_recording(i,j) = cp_estimate_error_Frob (li_A_true, w, li_A_cpca,  v_lambda_cpca, v_r_init(j), K);
        [max_diff_norm, ~] = cp_estimate_error_angle_generalized (li_A_true, li_A_cpca, v_r_init(j), r, K) ;
        Angleerr_cpca_recording(i,j) = max_diff_norm;


        [li_A_ico, v_lambda_ico, ~] = ICO (K, v_r_init(j),  Cov_T, li_A_cpca, Tol, MaxIter);
        Froberr_ico_recording(i,j)= cp_estimate_error_Frob (li_A_true, w, li_A_ico, v_lambda_ico, v_r_init(j), K);
        [max_diff_norm, ~] = cp_estimate_error_angle_generalized (li_A_true,li_A_ico, v_r_init(j), r, K) ;
        Angleerr_ico_recording(i,j) = max_diff_norm;

    end

    frac = i / N;
    waitbar(frac, h, sprintf('process：%d%%', round(100*frac)));
end


mean_Froberr_cpca = mean(log(Froberr_cpca_recording),1);
mean_Froberr_ico = mean(log(Froberr_ico_recording),1);

mean_Angleerr_cpca = mean(log(Angleerr_cpca_recording),1);
mean_Angleerr_ico = mean(log(Angleerr_ico_recording),1);


fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize =[fig_pos(3) fig_pos(4)];
hold on;
plot(v_r_init, mean_Froberr_cpca , '-o', 'LineWidth', 2, 'MarkerSize',6);
plot(v_r_init, mean_Froberr_ico,  '-s', 'LineWidth', 2, 'MarkerSize',6);
hold off;


xlabel('chosen rank');                   
ylabel('Mean Log HS Norm Error');               
legend({'CPCA','CPCA+ICO'}, 'Location','best');
grid on;    

figure; 
hold on;
plot(v_r_init, mean_Angleerr_cpca , '-o', 'LineWidth', 2, 'MarkerSize',6);
plot(v_r_init, mean_Angleerr_ico,  '-s', 'LineWidth', 2, 'MarkerSize',6);
hold off;


xlabel('chosen rank');                   
ylabel('Mean Log Angle Error');               
legend({'CPCA','CPCA+ICO'}, 'Location','best');
grid on;