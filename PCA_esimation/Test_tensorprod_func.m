A = randn(2,3,4,2,3,4);
b1 = randn(2,1);
b2 = randn(3,1);
b3= randn(4,1);

B13 = squeeze(tensorprod(b1,b3));
B13_2 = tensorprod(B13, B13);

k = 2; K = 3;
Check_results1 = squeeze(tensorprod(A, B13_2, [1:k-1, k+1:K, K+1:K+k-1, K+k+1:2*K], 1:(2*K-2)));

Check_results2 = squeeze(tensorprod(tensorprod(tensorprod(tensorprod(A,b1,1,1),b3,2,1),b1,2,1), b3,3,1));