function b = bounds_right(X, F, h)
%BOUNDS_RIGHT  Weak (Theorem 3.9) and strong (Theorems 3.12, 3.13) bounds for A*(I+F), A = Q*X.
%   b.Y_weak, b.Y_strong bound ||dX*inv(X)||_F;  b.X_weak_rel bounds ||dX||_F/||X||_2;
%   b.X_strong bounds ||dX||_F;  b.Q_weak, b.Q_strong bound ||dQ||_F.
n = size(X,1); Xi = inv(X); W = X*F*Xi; Fn = norm(F,'fro'); J = Jset(n); s2 = sqrt(2);
om = cond(X)*Fn;
b.cond_weak = om < sqrt(3/2) - 1;
if b.cond_weak
    y = s2*(2*om+om^2)/(1 + sqrt(1 - 4*om - 2*om^2)); b.Y_weak = y;
    Ds = scalings_X(X); bx = Inf; bq = Inf;
    for k = 1:numel(Ds)
        D = Ds{k}; sg = varsigma_D(D);
        bx = min(bx, (sqrt(1 + sg^2) + om)*cond(D\X)*Fn/(1 - y));
        if isempty(J)
            bq = 0; % No strict lower-cone columns when n <= 2.
        else
            bq = min(bq, s2*sg*norm(D\X)*norm(X(J,J)\D(J,J))*norm(F(:,J),'fro'));
        end
    end
    b.X_weak_rel = bx; b.Q_weak = (bq + (om^2 + y^2)/s2)/(1 - y);
else
    b.Y_weak = Inf; b.X_weak_rel = Inf; b.Q_weak = Inf;
end
if nargin < 3 || isempty(h), h = HXs_norm(X); end
XF = X*F; c = norm(upx(W + W')*X,'fro') + h*norm(XF)*norm(XF,'fro');
b.cond_strongX = (4*h*c < 1) && norm(F) < 1;
if b.cond_strongX, b.X_strong = lyap_root(c, h); else, b.X_strong = Inf; end
a = norm(upx(W + W' + W'*W),'fro');
b.cond_strongY = 2*s2*a < 1;
rho = lyap_root(a, 1/s2); b.Y_strong = rho;
if rho < 1
    b.Q_strong = (norm(W - upx(W + W'),'fro') + (norm(W)*norm(W,'fro') + rho^2)/s2)/(1 - rho);
else
    b.Q_strong = Inf;
end
end
