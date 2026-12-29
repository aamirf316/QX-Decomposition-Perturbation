function [x, D, D2] = cheb_lobatto(N)
%CHEB_LOBATTO  Chebyshev-Lobatto points x_j = cos(j*pi/N), j = 0..N, and the first and second
%   differentiation matrices (made exactly skew-centrosymmetric and centrosymmetric).
j = (0:N)'; x = cos(pi*j/N);
c = [2; ones(N-1,1); 2].*(-1).^j;
dX = x - x';
D = (c*(1./c)')./(dX + eye(N+1));
D = D - diag(sum(D,2));
D = (D - rot90(D,2))/2;
D2 = D*D; D2 = (D2 + rot90(D2,2))/2;
end
