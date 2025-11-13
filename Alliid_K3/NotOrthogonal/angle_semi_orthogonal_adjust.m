function [Anew] = angle_semi_orthogonal_adjust (A, tol)

    [d,r] = size(A);
    U = triu(randn(r), 1); 
    Mmax = max(abs(U+U'), [], 'all'); 

    delta = tol / Mmax; 
    L = eye(r) + delta * U;  
    Anew = A * L;
    Anew = Anew ./ vecnorm(Anew,2,1);


end