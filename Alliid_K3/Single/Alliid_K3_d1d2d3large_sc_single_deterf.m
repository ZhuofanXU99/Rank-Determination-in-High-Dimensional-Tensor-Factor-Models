clear;

d = [300;300;200];
K = length(d);
r = 4;


d_prod = prod(d);

[S , Sc, idxS, idxSc] = obtain_balanced_S (d,1e-3);
dS = prod(S);
dSc = prod(Sc);

sigma = 1;
w = [105; 90; 75; 50];


li_cp_compo_r = Generate_CP_component (d,K,r);

SNR = w.^2 ./ sigma^2; 
Phase_Transition = SNR > sqrt(d_prod);

c = dS/dSc;

Theoretic_Spike = SNR/sqrt(d_prod) + sqrt(d_prod)./SNR ;
Theoretic_Spike = Theoretic_Spike(SNR > sqrt(d_prod));

I_dS = eye(dS);

N = 500;

eig_Tau = zeros(dS,1);

for i = 1:N
    disp(['Now is  ', num2str(i), ' / ', num2str(N), ' iteration']);
    Tensor_X = Generate_CP_Tensor_single(d, r, w,li_cp_compo_r, sigma);
    Mat_X =  tensor_to_mat_S (Tensor_X,  S, Sc, idxS, idxSc);
    M = (Mat_X * Mat_X')/dSc ;
    
    Tau0 = sqrt(dSc / dS)/sigma^2 * (M - sigma^2 * I_dS);
    eig_Tau = eig_Tau + eig(Tau0);
end

mean_eig_Tau = eig_Tau/N;


edges=linspace(-2-eps,2+eps,600);

fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize =[fig_pos(3) fig_pos(4)];

set(0,'defaultTextInterpreter','latex');
set(0,'defaultLegendInterpreter','latex');
set(0,'defaultAxesTickLabelInterpreter','latex');


histogram(mean_eig_Tau(1:dS-r),'Normalization','pdf', 'EdgeColor', 'white','DisplayName','Empirical Bulk Density');
hold on;
mu = sqrt(4 - abs(edges).^2)/(2*pi);
plot(edges,mu,'r', 'Linewidth',2, 'DisplayName', 'Density of Semi-Circular Law');
axis([-2.5 6.3  0 0.47]);
hold on;

bar(mean_eig_Tau(dS-r+1:end), 0.05*ones(r,1), 0.6, 'yellow','DisplayName','Emipirical Top Eigenvalues');
hold on;

for j = 1: length(Theoretic_Spike)
    plot(Theoretic_Spike(j), 0, 'ro', 'MarkerFaceColor', 'g', 'DisplayName','Theoretic Spikes');
end

xlabel('Eigenvalues');
ylabel('Density');
legend('Interpreter', 'latex');