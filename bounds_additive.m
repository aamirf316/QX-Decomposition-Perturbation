function b = bounds_additive(Q, X, dA)
%BOUNDS_ADDITIVE  Numerical additive comparisons adapted from Farooq, Khan, Rani and Rahim
%   (Linear Multilinear Algebra, 2025) for A + dA:
%   b.aX1 = (2.2)/||X||_2, b.aQ1 = (2.3)  (weak, refined matrix equation approach),
%   b.aX2 = (2.21)/||X||_2, b.aQ2 = bound of Remark 2.5 with ||dX||_F replaced by (2.21) (strong).
%   NaN means that the condition of the bound fails.  Uses Kronecker products (moderate m*n only).
[m,n] = size(Q); Xi = inv(X); dl = norm(dA,'fro'); nX = norm(X); s2 = sqrt(2);
% For odd n these are numerical comparisons, using the all-parity masks.
% The Q linear term is dA/X, with inverse transpose in vec coordinates.
if norm(dA*Xi,2)>=1
    b.aX1=NaN; b.aX2=NaN; b.aQ1=NaN; b.aQ2=NaN; return
end
t = norm(Q'*dA*Xi,'fro');
if t <= sqrt(3/2) - 1
    Ds = scalings_X(X); best = Inf;
    for k = 1:numel(Ds), best = min(best, sqrt(1 + varsigma_D(Ds{k})^2)*cond(Ds{k}\X)); end
    b.aX1 = (sqrt(6) + sqrt(3))*best*dl/nX;
    b.aQ1 = (2*s2 + 2)*norm(Xi)*dl + (2*sqrt(3) + sqrt(6))*t;
else
    b.aX1 = NaN; b.aQ1 = NaN;
end
w = reshape(mask_upx(n), [], 1); Mu = spdiags(w,0,n^2,n^2); I = speye(n^2); Mx = I(w > 0,:);
Pi = spalloc(m*n,m*n,m*n);
for i = 1:m, for j = 1:n, Pi((i-1)*n + j, (j-1)*m + i) = 1; end, end
K = kron(Xi', Q') + kron(Q', Xi')*Pi; T = Mx*kron(X', eye(n))*Mu;
gx = norm(full(T*K),2); hx = norm(full(T*kron(Xi', Xi')),2); s = gx*dl + hx*dl^2;
if hx*s < 1/4
    rho = 2*s/(1 + sqrt(1 - 4*hx*s)); b.aX2 = rho/nX;
    GQ = kron(Xi', eye(m)) - kron(eye(n), Q)*Mu*K; hq = norm(full(Mu*kron(Xi', Xi')),2);
    if norm(Xi)*rho <= 1/s2, b.aQ2 = (2 + s2)*(hq*(dl^2 + rho^2) + norm(full(GQ),2)*dl); else, b.aQ2 = NaN; end
else
    b.aX2 = NaN; b.aQ2 = NaN;
end
end
