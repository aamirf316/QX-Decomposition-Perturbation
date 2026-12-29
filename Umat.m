function U = Umat(k)
%UMAT  Orthogonal matrix U_k with U_k'*C*U_k block diagonal for every centrosymmetric C.
h = floor(k/2); U = zeros(k);
U(1:h,1:h) = eye(h);            U(1:h,k-h+1:k) = eye(h);
U(k-h+1:k,1:h) = fliplr(eye(h)); U(k-h+1:k,k-h+1:k) = -fliplr(eye(h));
if mod(k,2) == 1, U(h+1,h+1) = sqrt(2); end
U = U/sqrt(2);
end
