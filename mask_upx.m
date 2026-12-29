function W = mask_upx(n)
%MASK_UPX  Entrywise weights of the operator upx: upx(C) = W.*C.
%   1 on the double cone off the diagonals, 1/2 on the diagonal and the antidiagonal, 0 elsewhere.
W = zeros(n); h = floor(n/2);
for j = 1:h
    W(1:j-1,j) = 1; W(n-j+2:n,j) = 1; W(j,j) = 0.5; W(n-j+1,j) = 0.5;
end
if mod(n,2) == 1, W(:,h+1) = 1; W(h+1,h+1) = 0.5; end
W(:,n-h+1:n) = rot90(W(:,1:h),2);
end
