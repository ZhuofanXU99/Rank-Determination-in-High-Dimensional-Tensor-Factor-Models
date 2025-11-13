clear;
clc;
d = [30;30;30];
K = length(d);
[M, Mc] =  generate_sparse_01tensor(d, [], 0.5);
lambda = 6;
r_init = 10;
MaxIter = 500;
Tol = 1e-5;
init_method = 'random';
%r = 3;
%w = [22,18,14];
%sigma = 1;

N = 100;

r_recording = zeros(N,1);


A_tri_cp = {}; %------------------------------------------
for r = 1:3
    for i = 1:30
        A_tri_cp{r}(i,1) = sin( 2*pi*(r/30)*i );
        A_tri_cp{r}(i,2) = cos( 2*pi*(r/30)*i );
        A_tri_cp{r}(i,3) = sign( sin( 0.5*pi*i ) );
    end
end
X = zeros(d');

for r = 1:3
    a_1 = A_tri_cp{1}(:,r);
    a_2 = A_tri_cp{2}(:,r);
    a_3 = A_tri_cp{3}(:,r);
    
    X = X + squeeze(tensorprod(tensorprod(a_1, a_2),a_3));
end

p = 0.1;     
H = max(X(:));       
nnz_total = d(1)*d(2)*d(3);
num_out = round(p * nnz_total);

for i = 1: N
    X_flat = X(:);
    idx_outliers = randperm(nnz_total, num_out);
    X_flat(idx_outliers) = (2*rand(num_out,1)-1) * H;
    X_use = reshape(X_flat, d');
    X_use = X_use + 0.1*randn(d');
    X_use = X_use .* M;
    [w, A_set] = RTPM_initK3 (X_use, r_init, MaxIter/2, MaxIter/2);

    S_record = zeros(MaxIter, r_init);
    
    for j = 1:MaxIter
        disp(['Outside Now is  ', num2str(j), ' / ', num2str(MaxIter), ' iteration']);
        Xr = X_use;
        w_pre = w;
        for r = 1:r_init
            disp(['Inside Now is  ', num2str(r), ' / ', num2str(r_init), ' iteration']);
            if w(r) ~= 0
                all1_r_1 = ones(r-1,1);
                % Update a1-----------------------------
                a_r1_1 = squeeze(tensorprod(tensorprod(Xr, A_set{2}(:,r), 2,1), A_set{3}(:,r), 2,1)) / w(r);
                if r ==1 
                    a_r1 = a_r1_1;
                else
                    A_1_1tor_1 = A_set{1}(:,1:r-1);
                    a_r1_2 = A_1_1tor_1 * diag(A_1_1tor_1'* a_r1_1) * all1_r_1 ;
                    a_r1 = a_r1_1 - a_r1_2;
                end
                a_r1 = a_r1/ norm(a_r1);
                A_set{1}(:,r) = a_r1;

                % Update a2--------------------------
                a_r2_1 = squeeze(tensorprod(tensorprod(Xr, A_set{1}(:,r), 1,1), A_set{3}(:,r), 2,1)) / w(r);
                if r == 1
                    a_r2 = a_r2_1;
                else
                   A_2_1tor_1 = A_set{2}(:,1:r-1); 
                   a_r2_2 = A_2_1tor_1 * diag(A_2_1tor_1'* a_r2_1) * all1_r_1 ;
                   a_r2 = a_r2_1 - a_r2_2;
                end
                a_r2 = a_r2/ norm(a_r2);
                A_set{2}(:,r) = a_r2;

                % Update a3--------------------------
                a_r3_1 = squeeze(tensorprod(tensorprod(Xr, A_set{1}(:,r), 1,1), A_set{2}(:,r), 1,1)) / w(r);
                if r == 1
                    a_r3 = a_r3_1;
                else
                   A_3_1tor_1 = A_set{3}(:,1:r-1); 
                   a_r3_2 = A_3_1tor_1 * diag(A_3_1tor_1'* a_r3_1) * all1_r_1 ;
                   a_r3 = a_r3_1 - a_r3_2;
                end
                a_r3 = a_r3/ norm(a_r3);
                A_set{3}(:,r) = a_r3;
                
                % Update w--------------------------
                a123 = squeeze(tensorprod(tensorprod(a_r1, a_r2),a_r3)); % squeeze is important to ensure no order with 1 dimension.
                S = tensorprod(Xr, a123, 'all');
                S_record(j,r) = S;
                
                if S > lambda
                    w(r) = S - lambda;
                elseif S < - lambda
                    w(r) = S + lambda;
                else
                    w(r) = 0;
                end
            end
            % Update Xr--------------------------
            Xr = Xr - w(r) * a123;
        end
        Z = X_use - Xr;
        X_use = X_use.* M + Z.* Mc;
        if norm(w - w_pre)/ norm(w) < Tol
            break;
        else
            continue;
        end
    end
    r_cp_trel1 = nnz(w);

    r_recording(i) = r_cp_trel1;







end