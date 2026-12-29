function J = Jset(n)
%JSET  Columns of an n x n matrix that contain positions below the double cone.
%   All columns except the middle one (n odd) or the two middle ones (n even).
h = floor(n/2);
if mod(n,2) == 1, mid = h+1; else, mid = [h, h+1]; end
J = setdiff(1:n, mid);
end
