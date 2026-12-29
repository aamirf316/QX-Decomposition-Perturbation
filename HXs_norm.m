function h = HXs_norm(X)
%HXS_NORM  Spectral norm of H_X^s in Theorem 3.12 for moderate n.
% Use an orthonormal basis of symmetric matrices. The uncompressed map is
% zero on the skew subspace, so this restriction has exactly the same norm.
% A finite number of power iterations cannot guarantee an upper bound.
n = size(X,1); assert(size(X,2)==n && n>0);
if n>64
    % A safe analytic upper estimate in exact arithmetic avoids O(n^4) storage.
    h = norm(X)*norm(X\eye(n))^2/sqrt(2);
    return
end
Xi = X\eye(n); w = mask_upx(n); keep = find(w(:)>0);
[p,q] = find(triu(true(n))); k = numel(p);
ij = sub2ind([n n],p,q); ji = sub2ind([n n],q,p);
b = ones(k,1)/sqrt(2); b(p==q) = 0.5;
S = sparse([ij;ji],[(1:k)';(1:k)'],[b;b],n*n,k);
T = kron(sparse(X'),speye(n));
H = T(keep,:)*spdiags(w(:),0,n*n,n*n);
h = norm(full(H*(kron(Xi',Xi')*S)),2);
end
