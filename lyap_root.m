function r = lyap_root(a, c)
%LYAP_ROOT  Smaller root of c*r^2 - r + a = 0 (Inf unless the strict test holds).
disc = 1 - 4*a*c;
if disc > 0, r = 2*a/(1 + sqrt(disc)); else, r = Inf; end
end
