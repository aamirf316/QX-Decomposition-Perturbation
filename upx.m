function Y = upx(C)
%UPX  Upper double-cone part of C with halved diagonal and antidiagonal entries.
Y = mask_upx(size(C,1)).*C;
end
