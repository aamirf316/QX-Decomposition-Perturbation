function c = chang_li_blockwise(A, E)
%CHANG_LI_BLOCKWISE  Bound of Chang and Li (2011, Theorem 3.1) applied to the two QR problems into which
%   the QX decomposition splits (Remark 2.6); it bounds ||dX*inv(X)||_F and ||dQ||_F.
[m,n] = size(A); Um = Umat(m); Un = Umat(n); p = ceil(m/2); q = ceil(n/2);
B = Um'*A*Un; Eb = Um'*E*Um; c = 0;
blk = {1:p, 1:q; p+1:m, q+1:n};
for k = 1:2
    if isempty(blk{k,2}), continue, end
    [Qb,~] = qr(B(blk{k,1},blk{k,2}),0); EP = Eb(blk{k,1},blk{k,1})*(Qb*Qb');
    if norm(EP)>=1, c=Inf; return, end
    c = c + (sqrt(2)*norm(EP,'fro')/(1 - norm(EP)))^2;
end
c = sqrt(c);
end
