clear;

d = [20;20;20;20;20;20];
K = length(d);
r = 4;


d_prod = prod(d);

[S , Sc, idxS, idxSc] = obtain_balanced_S (d,1e-3);
dS = prod(S);
dSc = prod(Sc);

sigma = 1;
w = [225; 180 ; 130; 80];


li_cp_compo_r = Generate_CP_component (d,K,r);

SNR = w.^2 ./ sigma^2; 
Phase_Transition = SNR > sqrt(d_prod);

c = dS/dSc;

Theoretic_Spike = w.^2/dSc + sigma^2 + c*sigma^2.*(w.^2 /dSc  +sigma^2)./(w.^2/dSc);
Theoretic_Spike = Theoretic_Spike(Phase_Transition);

a = sigma^2*(1-sqrt(c))^2;
b = sigma^2*(1+sqrt(c))^2;

N = 500;

eig_M = zeros(dS,1);

for i = 1:N
    disp(['Now is  ', num2str(i), ' / ', num2str(N), ' iteration']);
    Tensor_X = Generate_CP_Tensor_single(d, r, w,li_cp_compo_r, sigma);
    Mat_X =  tensor_to_mat_S (Tensor_X,  S, Sc, idxS, idxSc);
    M = (Mat_X * Mat_X')/dSc ;
    eig_M = eig_M + eig(M);
end

mean_eig_M = eig_M/N;

edges=linspace(a-eps,b+eps,1000);

fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize =[fig_pos(3) fig_pos(4)];

set(0,'defaultTextInterpreter','latex');
set(0,'defaultLegendInterpreter','latex');
set(0,'defaultAxesTickLabelInterpreter','latex');

histogram(mean_eig_M(1:dS-r),'Normalization','pdf', 'EdgeColor', 'white','DisplayName','Empirical Bulk Density');
hold on;
mu = sqrt( max(edges-a,0).*max(b-edges,0) )/2/pi/c/sigma^2./edges;
plot(edges,mu,'r', 'Linewidth',2, 'DisplayName', 'Density of MP Law');
axis([a-0.5 b+5  0 1.6]);
hold on;

bar(mean_eig_M(dS-r+1:dS), 0.3*ones(r,1), 0.05, 'yellow','DisplayName','Emipirical Top Eigenvalues');
hold on;

for j = 1: length(Theoretic_Spike)
    plot(Theoretic_Spike(j), 0, 'ro', 'MarkerFaceColor', 'g', 'DisplayName','Theoretic Spikes');
end

xlabel('Eigenvalues');
ylabel('Density');
legend('Interpreter', 'latex');