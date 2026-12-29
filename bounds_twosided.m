function b = bounds_twosided(Q, X, E, F)
%BOUNDS_TWOSIDED  Weak (Theorem 3.14) and strong (Theorem 3.15) bounds for (I+E)*A*(I+F).
%   The shared normalized estimates reduce to their one-sided versions.
[~,n] = size(Q); Xi = inv(X); s2 = sqrt(2); J = Jset(n);
Phi = E*Q; M = Q'*Phi; W = X*F*Xi; C = M + M' + Phi'*Phi;
S = C + W + W' + W'*W + C*W + W'*C + W'*C*W; K = M + W;
mu = norm(M,'fro'); p2 = norm(Phi); pF = norm(Phi,'fro');
om = cond(X)*norm(F,'fro'); c = 2*norm(M) + p2^2;
s = p2*pF + om^2 + 2*c*om + c*om^2; beta = 2*mu + 2*om + s;
b.cond_weak = beta < 1/2;
if b.cond_weak
    y = s2*beta/(1 + sqrt(1 - 2*beta)); b.Y_weak = y;
    Ds = scalings_X(X); thR = Inf; bx = Inf; nX = norm(X);
    for k = 1:numel(Ds)
        D = Ds{k}; sg = varsigma_D(D);
        if isempty(J)
            thR = 0; % No strict lower-cone columns when n <= 2.
        else
            thR = min(thR, s2*sg*norm(D\X)*norm(X(J,J)\D(J,J))*norm(F(:,J),'fro'));
        end
        rD = nX*norm(F,'fro')*norm(Xi*D);
        num = sqrt(1 + sg^2)*(norm(M*D,'fro') + rD) + p2*norm(Phi*D,'fro') + (om + c + om*c)*rD + om*norm(C*D,'fro');
        bx = min(bx, norm(D\X)/nX*num/(1 - y));
    end
    th = s2*norm(M(:,J),'fro') + thR;
    b.Q_weak = sqrt((th + mu*om + (s + y^2)/s2)^2 + ((1 + om)*norm(Phi - Q*M,'fro'))^2)/(1 - y);
    b.X_weak_rel = bx;
else
    b.Y_weak = Inf; b.Q_weak = Inf; b.X_weak_rel = Inf;
end
a = norm(upx(S),'fro'); b.cond_strong = 2*s2*a < 1;
rho = lyap_root(a, 1/s2); b.Y_strong = rho;
sp = p2*pF + norm(W)*norm(W,'fro') + 2*norm(C)*norm(W,'fro') + norm(C)*norm(W)*norm(W,'fro');
if rho < 1
    T1 = Phi + Q*W - Q*upx(K + K');
    b.Q_strong = (norm(T1,'fro') + p2*norm(W,'fro') + (sp + rho^2)/s2)/(1 - rho);
else
    b.Q_strong = Inf;
end
end
