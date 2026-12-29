function [out,entry]=condition_test(m,n,model)
entry=[];
% model 1=left, 2=right, 3=joint, 4=independent paired row weights
[i,j]=ndgrid(1:m,1:n); A=csym(sin(i.*j)+cos(i+2*j));
[Q,X]=qx_cs(A); assert(rank(A)==n && norm(A-Q*X,'fro')<1e-10);
h=1e-5; mask=mask_upx(n); keep=mask>0; L=orbit(m); R=orbit(n);
% Predicted norms in reduced n-by-n coordinates
for j=1:numel(R)
    W=X*R{j}/X;
    G=W.*(mask==0); T(:,j)=G(:);
    G=upx(W+W'); XR(:,j)=G(:);
    G=upx(R{j}+R{j}'); XL(:,j)=G(:);
end
if n>=3, ql=sqrt(2); xl=sqrt(2);
else, ql=double(m~=n && ~(m==2 && n==1)); xl=1; end
qrgt=sqrt(2)*norm(T);
pred=[ql xl;qrgt norm(XR);hypot(ql,qrgt) norm([XL XR])];
Es={}; Fs={};
if model==1 || model==3
    for j=1:numel(L), Es{end+1}=L{j}; Fs{end+1}=zeros(n); end
end
if model==2 || model==3
    for j=1:numel(R), Es{end+1}=zeros(m); Fs{end+1}=R{j}; end
end
if model==4
    for j=1:ceil(m/2)
        r=zeros(m,1);r([j,m+1-j])=1;Es{j}=diag(r);Fs{j}=zeros(n);
    end
end
for j=1:numel(Es)
    E=Es{j};F=Fs{j};Z=E*Q+Q*(X*F/X); K=Q'*Z; Y=upx(K+K'); D=Z-Q*Y;
    [qp,xp]=qx_cs((eye(m)+h*E)*A*(eye(n)+h*F));
    [qm,xm]=qx_cs((eye(m)-h*E)*A*(eye(n)-h*F));
    dq=(qp-qm)/(2*h); dx=(xp-xm)/(2*h);
    JQ(:,j)=D(:); FDQ(:,j)=dq(:);
    if model==4
        V=Y*X; JX(:,j)=V(keep); FDX(:,j)=dx(keep);
    else
        V=dx/X; JX(:,j)=Y(:); FDX(:,j)=V(:);
    end
end
if model==4
    % The row for X(1,3) in the original coordinates of the double cone.
    idx=find(keep); row=find(idx==sub2ind([n n],1,3));
    total=sum(abs(JX(row,:))); val=abs(X(1,3));
    entry=[total val total/val];
    out=[scores(JQ,Q(:)),scores(FDQ,Q(:));scores(JX,X(keep)),scores(FDX,X(keep))];
    return
end
out.pred=pred(model,:); out.fd=[norm(FDQ),norm(FDX)];
assert(max(abs(out.pred-[norm(JQ) norm(JX)]))<1e-9);
out.gap=abs(out.pred-out.fd);
end

function C=orbit(n)
C=cell(1,ceil(n^2/2));
for j=1:numel(C)
    M=zeros(n);M(j)=1;M=M+rot90(M,2);C{j}=M/norm(M,'fro');
end
end

function s=scores(J,v)
w=sum(abs(J),2);scale=abs(v);scale(scale==0)=1;
s=[norm(J)*sqrt(size(J,2))/norm(v),max(w)/max(abs(v)),max(w./scale)];
end
