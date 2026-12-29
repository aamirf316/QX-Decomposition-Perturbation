function b = bounds_left(Q, E)
%BOUNDS_LEFT  Weak (Theorem 3.1) and strong (Theorems 3.4, 3.5) bounds for (I+E)*A, A = Q*X.
%   b.Y_weak, b.Y_strong bound ||dX*inv(X)||_F (hence ||dX||_F/||X||_2);
%   b.Q_weak, b.Q_strong bound ||dQ||_F.  Inf means that the condition of the bound fails.
[~,n] = size(Q); Phi = E*Q; M = Q'*Phi; J = Jset(n);
p2 = norm(Phi); pF = norm(Phi,'fro'); s2 = sqrt(2);
beta = 2*norm(M,'fro') + p2*pF;
b.cond_weak = beta < 1/2;
if b.cond_weak
    y = s2*beta/(1 + sqrt(1 - 2*beta));
    b.Y_weak = y;
    b.Q_weak = sqrt((s2*norm(M(:,J),'fro') + (p2*pF + y^2)/s2)^2 + norm(Phi - Q*M,'fro')^2)/(1 - y);
else
    b.Y_weak = Inf; b.Q_weak = Inf;
end
a = norm(upx(M + M' + Phi'*Phi),'fro');
b.cond_strong = 2*s2*a < 1;
rho = lyap_root(a, 1/s2); b.Y_strong = rho;
if rho < 1
    b.Q_strong = (norm(Phi - Q*upx(M + M'),'fro') + (p2*pF + rho^2)/s2)/(1 - rho);
else
    b.Q_strong = Inf;
end
end
