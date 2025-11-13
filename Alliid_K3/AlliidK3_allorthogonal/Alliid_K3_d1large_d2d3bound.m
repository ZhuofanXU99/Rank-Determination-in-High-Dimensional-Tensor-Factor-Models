clear;
%d = [200;4;4]; 
%d = [100;4;4];
d = [400;4;4]; 
%T = 200;
%T = 100;
T = 400;
K = length(d);
r = 4;
d_prod = prod(d);
w = [7;5;3;2];
sigma = 1;
I_T = eye(T);
[li_cp_compo_r, li_semi_unitary] = Generate_CP_component (d,K,r);

SNR = w.^2 ./ sigma^2; 
c = d_prod / T;
Phase_Transition = SNR > sqrt(c);
Theoretic_Spike = w.^2 + sigma^2 + c*sigma^2.*(w.^2+sigma^2)./(w.^2);
Theoretic_Spike = Theoretic_Spike(SNR > sqrt(c));

a = sigma^2*(1-sqrt(c))^2;
b = sigma^2*(1+sqrt(c))^2;

N = 500;

eig_S = zeros(d_prod,1);
%non_zero_eig_index = d_prod *(1 - 1/c) + 1;

for i = 1:N
    Tensor_X = Generate_CP_Tensor(d, T, r, w,li_cp_compo_r, sigma);
    Vec_X = tensorSeq_to_vecSeq(Tensor_X);
    S_T = (Vec_X * Vec_X')/T ;
    eig_S = eig_S + eig(S_T);
end

mean_eig_S = eig_S/N;
edges=linspace(a-eps,b+eps,1000);


fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize =[fig_pos(3) fig_pos(4)];

set(0,'defaultTextInterpreter','latex');
set(0,'defaultLegendInterpreter','latex');
set(0,'defaultAxesTickLabelInterpreter','latex');

histogram(mean_eig_S(1:d_prod-r+1),'Normalization','pdf', 'EdgeColor', 'white','DisplayName','Empirical Bulk Density');
hold on;
mu = sqrt( max(edges-a,0).*max(b-edges,0) )/2/pi/c/sigma^2./edges;
plot(edges,mu,'r', 'Linewidth',2, 'DisplayName', 'Density of MP Law');
axis([a-1 b+50  0 0.006]);
hold on;

bar(mean_eig_S(d_prod-r+1:d_prod), 0.001*ones(r,1), 0.2, 'yellow','DisplayName','Emipirical Top Eigenvalues');
hold on;

for j = 1: length(Theoretic_Spike)
    plot(Theoretic_Spike(j), 0, 'ro', 'MarkerFaceColor', 'g', 'DisplayName','Theoretic Spikes');
end

xlabel('Eigenvalues');
ylabel('Density');
legend('Interpreter', 'latex');
