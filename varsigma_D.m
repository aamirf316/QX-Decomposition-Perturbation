function s = varsigma_D(D)
%VARSIGMA_D  max delta_beta/delta_alpha, 1 <= alpha < beta <= ceil(n/2), for a scaling D in D_n.
d = diag(D); n = numel(d); [a,b] = find(mask_upx(n) == 0);
if isempty(a), s = 0; else, s = max(d(a)./d(b)); end
end
