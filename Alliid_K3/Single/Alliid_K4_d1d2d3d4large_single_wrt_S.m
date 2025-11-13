clear;

d = [100;100;100;100];
K = length(d);
r = 4;

d_prod = prod(d);

[S , Sc, idxS, idxSc] = obtain_balanced_S (d,1e-3);
dS = prod(S);
dSc = prod(Sc);

Sprime = 100;
Scprime = [100;100;100];
idxSprime = 1;
idxScprime = [2,3,4];
dSprime = prod(Sprime);
dScprime = prod(Scprime);

sigma = 1;

w = [180; 150; 130; 100];
li_cp_compo_r = Generate_CP_component (d,K,r);

SNR = w.^2 ./ sigma^2; 
Phase_Transition = SNR > sqrt(d_prod);

c = dS/dSc;

Theoretic_Spike = sigma^2 + c*sigma^2 + sqrt(c) * w.^2 ./ sqrt(d_prod) + sqrt(c) * sigma^4 * sqrt(d_prod) ./ w.^2;
Theoretic_Spike = Theoretic_Spike(SNR > sqrt(d_prod));

Theoretic_Spikeprime = SNR./ sqrt(d_prod) + sqrt(d_prod)./SNR;
Theoretic_Spikeprime = Theoretic_Spikeprime(SNR > sqrt(d_prod));

I_dSprime = eye(dSprime);
a = sigma^2*(1-sqrt(c))^2;
b = sigma^2*(1+sqrt(c))^2;

N = 500;


eig_S = zeros(dS,1);
eig_Tau = zeros(dSprime,1);


for i = 1: N
   disp(['Now is  ', num2str(i), ' / ', num2str(N), ' iteration']);
   Tensor_X = Generate_CP_Tensor_single(d, r, w,li_cp_compo_r, sigma);
   Mat_X =  tensor_to_mat_S (Tensor_X,  S, Sc, idxS, idxSc);
   M = (Mat_X * Mat_X')/dSc ;
   eig_S= eig_S + eig(M);

   Mat_Xprime = tensor_to_mat_S (Tensor_X,  Sprime, Scprime, idxSprime, idxScprime);
   Mprime = (Mat_Xprime * Mat_Xprime')/dScprime;
   Tau0 = sqrt(dScprime / dSprime)/sigma^2 * (Mprime - sigma^2 * I_dSprime);
    eig_Tau = eig_Tau + eig(Tau0);
end

mean_eig_S = eig_S/N;
mean_eig_Tau = eig_Tau/N;

edges=linspace(a-eps,b+eps,600);

fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize =[fig_pos(3) fig_pos(4)];

set(0,'defaultTextInterpreter','latex');
set(0,'defaultLegendInterpreter','latex');
set(0,'defaultAxesTickLabelInterpreter','latex');

histogram(mean_eig_S(1:dS-r+1),'Normalization','pdf', 'EdgeColor', 'white','DisplayName','Empirical Bulk Density');
hold on;
mu = sqrt( max(edges-a,0).*max(b-edges,0) )/2/pi/c/sigma^2./edges;
plot(edges,mu,'r', 'Linewidth',2, 'DisplayName', 'Density of MP Law');
axis([a-0.5 b+7  0 1.5]);
hold on;

bar(mean_eig_S(dS-r+1:dS), 0.2*ones(r,1), 0.3, 'yellow','DisplayName','Emipirical Top Eigenvalues');
hold on;

for j = 1: length(Theoretic_Spike)
    plot(Theoretic_Spike(j), 0, 'ro', 'MarkerFaceColor', 'g', 'DisplayName','Theoretic Spikes');
end

xlabel('Eigenvalues');
ylabel('Density');
legend('Interpreter', 'latex');



edges=linspace(-2-eps,2+eps,600);
fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize =[fig_pos(3) fig_pos(4)];
set(0,'defaultTextInterpreter','latex');
set(0,'defaultLegendInterpreter','latex');
set(0,'defaultAxesTickLabelInterpreter','latex');

histogram(mean_eig_Tau(1:dSprime-r),8,'Normalization','pdf', 'EdgeColor', 'white','DisplayName','Empirical Bulk Density');
hold on;
mu = sqrt(4 - abs(edges).^2)/(2*pi);
plot(edges,mu,'r', 'Linewidth',2, 'DisplayName', 'Density of Semi-Circular Law');
axis([-2.5 6.3  0 0.47]);
hold on;

bar(mean_eig_Tau(dSprime-r+1:end), 0.05*ones(r,1), 0.2, 'yellow','DisplayName','Emipirical Top Eigenvalues');
hold on;

for j = 1: length(Theoretic_Spikeprime)
    plot(Theoretic_Spikeprime(j), 0, 'ro', 'MarkerFaceColor', 'g', 'DisplayName','Theoretic Spikes');
end

xlabel('Eigenvalues');
ylabel('Density');
legend('Interpreter', 'latex');