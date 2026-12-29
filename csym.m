function C = csym(C)
%CSYM  Centrosymmetric part (C + R*C*R)/2.
C = (C + rot90(C,2))/2;
end
