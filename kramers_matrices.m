function md = kramers_matrices(N, M, kT, h, a, gfun)
%KRAMERS_MATRICES  Chebyshev collocation of the Smoluchowski dynamics in the double well
%   U(x) = h*(x^2 - a^2)^2 with position-dependent friction gfun(x) on (-1,1), absorbing at +-1.
%   Backward (Kolmogorov) operator (1/gamma)(kT u'' - U' u')  ->  md.Ab = diag(1/gamma(y))*B
%   Forward (Fokker-Planck) operator (kT q)'' + (U' q)', q = p/gamma  ->  md.Af = C*diag(1/gamma(x))
%   Unknowns at the N-1 interior Lobatto points; equations at the same points (M = []) or at
%   M Chebyshev-Gauss points (rectangular least-squares collocation).  All matrices are centrosymmetric.
if nargin < 4 || isempty(h), h = 4; end
if nargin < 5 || isempty(a), a = 0.5; end
if nargin < 6 || isempty(gfun), gfun = @(s) 1 + 4*s.^2; end
[x, D, D2] = cheb_lobatto(N); xi = x(2:N); Up = @(s) 4*h*s.*(s.^2 - a^2);
if isempty(M)
    y = xi; P = eye(N+1); P = P(2:N,:);
else
    k = (1:M)'; y = cos((2*k - 1)*pi/(2*M)); y = (y - flipud(y))/2; P = bary_matrix(x, y);
end
PD1 = P*D; PD1 = PD1(:,2:N); PD2 = P*D2; PD2 = PD2(:,2:N);
PD1U = P*D*diag(Up(x)); PD1U = PD1U(:,2:N);
md.x = x; md.xi = xi; md.y = y; md.gamma = gfun; md.kT = kT;
md.B  = @(t) t*PD2 - diag(Up(y))*PD1;              % backward operator without friction
md.C  = @(t) t*PD2 + PD1U;                          % forward operator without friction
md.Ab = csym(diag(1./gfun(y))*md.B(kT));
md.Af = csym(md.C(kT)*diag(1./gfun(xi)));
end
