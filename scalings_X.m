function Ds = scalings_X(X)
%SCALINGS_X  Candidate centrosymmetric diagonal scalings used in the infima of the bounds.
n = size(X,1); h = ceil(n/2);
d1 = sqrt(sum(X.^2,2)); d1 = (d1 + flipud(d1))/2; d2 = d1;
for i = 2:h, d2(i) = min(d2(i-1), d1(i)); end
d2(n-h+1:n) = flipud(d2(1:h));
Ds = {diag(d1), diag(d2), eye(n)};
end
