function [Q,X] = qx_cs(A)
%QX_CS  Thin QX decomposition A = Q*X of a centrosymmetric A (m >= n, any parity of m and n).
%   Q is column perplectic orthogonal and X is an X-type matrix whose diagonal blocks in the
%   basis U_n have positive diagonal entries (unique decomposition).  Computed from two QR
%   factorizations of half size (Steele, Yalim and Welfert, 2018).
[m,n] = size(A); p = ceil(m/2); q = ceil(n/2);
assert(isreal(A) && isfloat(A) && m>=n && n>=1 && all(isfinite(A(:))), ...
    'Expected a finite real single or double matrix with m >= n >= 1.');
if norm(A-rot90(A,2),'fro')>500*eps(class(A))*max(1,norm(A,'fro'))
    error('qx_cs:centro','Input must be centrosymmetric.');
end
% Keep both transforms, QR factorizations and the reconstruction in the input precision.
Um = cast(Umat(m),class(A)); Un = cast(Umat(n),class(A)); B = Um'*A*Un;
Qd = zeros(m,n,class(A)); Xd = zeros(n,n,class(A));
blk = {1:p, 1:q; p+1:m, q+1:n};
for b = 1:2
    r = blk{b,1}; c = blk{b,2};
    if isempty(c), continue, end
    [Qb,Rb] = qr(B(r,c),0);
    if any(diag(Rb)==0), error('qx_cs:rank','Zero QR pivot. Full column rank is required.'); end
    % An exactly nonzero diagonal alone does not certify numerical rank.
    s = sign(diag(Rb));
    Qd(r,c) = Qb*diag(s); Xd(c,c) = diag(s)*Rb;
end
Q = Um*Qd*Un'; X = Un*Xd*Un';
end
