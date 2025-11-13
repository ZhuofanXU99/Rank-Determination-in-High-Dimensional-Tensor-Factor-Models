clear;
%d = [100;100;100];
%T = 100;
d = [200;100;100];
T = 200;
%d = [200;150;100];
%T = 300;


K = length(d);
r = 4;
d_prod = prod(d);
%w = [20;15;12;9];
w = [22;18;14;9];
sigma = 1;
I_T = eye(T);
li_cp_compo_r = Generate_CP_component (d,K,r);

SNR = w.^2 ./ sigma^2; 
c = d_prod / T;
Phase_Transition = SNR > sqrt(c);
Theoretic_Spike = SNR/sqrt(c) + sqrt(c)./SNR ;
Theoretic_Spike = Theoretic_Spike(SNR > sqrt(c));

N = 500;

eig_Tau = zeros(T,1);


for i = 1:N
    disp(['Now is  ', num2str(i), ' / ', num2str(N), ' iteration']);
    Tensor_X = Generate_CP_Tensor(d, T, r, w,li_cp_compo_r, sigma);
    Vec_X = tensorSeq_to_vecSeq(Tensor_X);
    Tau_Tinfty = sqrt(d_prod/T)/sigma^2 * ((Vec_X'* Vec_X /d_prod) - sigma^2 *I_T);
    eig_Tau = eig_Tau + eig(Tau_Tinfty);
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


histogram(mean_eig_Tau(1:T-r),'Normalization','pdf', 'EdgeColor', 'white','DisplayName','Empirical Bulk Density');
hold on;
mu = sqrt(4 - abs(edges).^2)/(2*pi);
plot(edges,mu,'r', 'Linewidth',2, 'DisplayName', 'Density of Semi-Circular Law');
axis([-2.5 6.3  0 0.47]);
hold on;

bar(mean_eig_Tau(T-r+1:end), 0.05*ones(r,1), 0.2, 'yellow','DisplayName','Emipirical Top Eigenvalues');
hold on;

for j = 1: length(Theoretic_Spike)
    plot(Theoretic_Spike(j), 0, 'ro', 'MarkerFaceColor', 'g', 'DisplayName','Theoretic Spikes');
end

xlabel('Eigenvalues');
ylabel('Density');
legend('Interpreter', 'latex');