clear;
clc;

%d = [20;20;20;20;20;20];
%d = [800;800;4];
d = [100;100;100;100];
[S , Sc, idxS, idxSc] = obtain_balanced_S (d,1e-3);
dS = prod(S);
dSc = prod(Sc);

K = length(d);

%w = [225; 180; 130];
%w = [70;55;40];
w = [180;150;130];
r = 3;
d_prod = prod(d);
sigma = 1;
Tol = 1e-4;
MaxIter = 250;
N = 100;


[li_cp_compo, li_A_true] = Generate_CP_component (d,K,r);

m = 100;
alpha = 0.005;
r_init = 10;
tic;
epsilon = Eps_by_Wishart_simulation(m,dS,dSc,alpha);
time_epsilon = toc;

lambda = 50;
init_method = 'CPCA_single';
[M, Mc] =  generate_sparse_01tensor(d, [], 0.5);

r_ER_recording = zeros(N,1); 
r_ER_time_recording = zeros(N,1);

%r_CPCA_recording = zeros(N,1); 
%r_CPCA_time_recording = zeros(N,1);

%r_ICO_recording = zeros(N,1); 
%r_ICO_time_recording = zeros(N,1);

r_TREL_recording = zeros(N,1); 
r_TREL_time_recording = zeros(N,1);

for i = 1:N
    disp(['Now is  ', num2str(i), ' / ', num2str(N), ' iteration']);
    Tensor_X = Generate_CP_Tensor_single(d, r, w,li_cp_compo, sigma);

    Mat_X =  tensor_to_mat_S (Tensor_X,  S, Sc, idxS, idxSc);
    MM = (Mat_X * Mat_X')/dSc ;
    tic;
    eig_M = eig(MM);
    [rER, ~] =  ER_Struct_fixeps(eig_M, epsilon,r_init);
    r_ER_time_recording(i) = toc;
    r_ER_recording(i) = rER;


   % [r_cpca, r_ico, time_cpca, time_ico] = rank_cpca_ico_single(d, K, w, r_init, li_A_true, Tensor_X, Tol, MaxIter);
    %r_CPCA_recording(i) = r_cpca;
    %r_CPCA_time_recording(i) = time_cpca;
    %r_ICO_recording(i) = r_ico;
    %r_ICO_time_recording(i) = time_ico;

    
    tic;
    [r_cp_trel1, ~] = TREL1_single (Tensor_X, M, Mc, lambda, r_init, MaxIter/2, Tol, init_method);
    r_TREL_time_recording(i) = toc;
    r_TREL_recording(i) = r_cp_trel1;


end

T_ER = tabulate(r_ER_recording);

%T_CPCA = tabulate(r_CPCA_recording);

%T_ICO = tabulate(r_ICO_recording);

T_TREL = tabulate(r_TREL_recording);

mean_time_seq = zeros(4,1);
mean_time_seq(1) = mean(r_ER_time_recording);
%mean_time_seq(2) = mean(r_CPCA_time_recording);
%mean_time_seq(3) = mean(r_ICO_time_recording);
mean_time_seq(4) = mean(r_TREL_time_recording); 