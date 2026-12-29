function [dY, dXrel, dQ] = exact_change(Q, X, E, F)
%EXACT_CHANGE  Changes of the QX factors of (I+E)*A*(I+F), A = Q*X, computed from the
%   reduction lemma: (I+E)*Q*(I+W) = Qh*Xh with W = X*F*inv(X); then X~ = Xh*X and Q~ = Qh.
%   This identity is exact. Rounding in W and cancellation in Y can affect small changes.
%   dY = ||dX*inv(X)||_F, dXrel = ||dX||_F/||X||_2, dQ = ||dQ||_F.
[m,n] = size(Q);
if isempty(E), E = zeros(m); end
if isempty(F), F = zeros(n); end
W = X*F/X; [Qh, Xh] = qx_cs((eye(m) + E)*Q*(eye(n) + W));
Y = Xh - eye(n); dY = norm(Y,'fro'); dXrel = norm(Y*X,'fro')/norm(X); dQ = norm(Qh - Q,'fro');
end
