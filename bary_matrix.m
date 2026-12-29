function P = bary_matrix(x, y)
%BARY_MATRIX  Barycentric interpolation matrix from the Chebyshev-Lobatto points x to points y.
x = x(:); y = y(:);
N = numel(x) - 1; w = (-1).^(0:N)'; w([1 end]) = w([1 end])/2;
P = zeros(numel(y), N+1);
for i = 1:numel(y)
    d = y(i) - x; k = find(abs(d) < 1e-14, 1);
    if ~isempty(k), P(i,k) = 1; else, t = w./d; P(i,:) = (t/sum(t))'; end
end
% Reflection is justified only for two grids with the same center.
if norm(x+flipud(x)-2*mean(x),inf)<1e-13 && norm(y+flipud(y)-2*mean(x),inf)<1e-13
    P = csym(P);
end
end
