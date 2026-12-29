function data = run_qx_check(makeFigure)
%RUN_QX_CHECK  Check weak/strong Q and reproduce Table 1 and Figure 1 (MATLAB R2024b).
%   run_qx_check;               % Table 1 and Figure 1
%   data = run_qx_check(false); % same data without opening a figure
% No toolboxes, previous QX scripts or input files are required. Output is
% written to qx_check_results/ in the current folder.
% Models 1,2,3 = left (p=1), right, two-sided with E*A*F ~= 0.
% Models 4,5 = additional left controls (p=0 and p=1/sqrt(2)).
% Ratios always divide additive by multiplicative bounds for the SAME dA.
% The additive weak bounds use Thm 2.1, strong X uses Eq. (2.21), and
% strong Q uses the computable adaptation of Remark 2.5 in the manuscript.
% Reference: Farooq et al., Linear Multilinear Algebra 73 (2025), 2687-2712,
% doi:10.1080/03081087.2025.2464652 (numbering of arXiv:2502.04698).
% The tight Q column uses the sharper additive denominator. For weak X we use
% the bound on norm(dX/X,'fro'), also valid for norm(dX,'fro')/norm(X).
% Weak Q uses the admissible scaling I. No post-selection of scalings.
if nargin < 1, makeFigure = true; end
out = fullfile(pwd,'qx_check_results');
if ~isfolder(out), mkdir(out); end
K = [1 2 5 10 50 100 1000 10000];
names = {'L','R','LR','L0','Lmid'};
s2 = sqrt(2); n = 6;
j = (1:n)'; depth = min(j,n+1-j);
mask = double(depth<depth.') + 0.5*double(depth==depth.');
I = eye(n); J = fliplr(I); N = numel(K);
Z = (I(:,3)*I(:,1).' + I(:,4)*I(:,6).')/s2;
B = (I(:,2)*I(:,1).' + I(:,5)*I(:,6).')/s2;
P = diag([0 0 1 1 0 0])/s2;
G = (Z+B)/s2;
header = ['model,kappa,eta,dA_F,E_F,F_F,EAF_F,x,q,' ...
    'add_wX,mult_wX,ratio_wX,add_wQ,mult_wQ,ratio_wQ,' ...
    'add_sX,mult_sX,ratio_sX,add_sQ,mult_sQ,ratio_sQ,' ...
    'add_sQ_tight,ratio_sQ_tight,rank_test,add_weak_test,add_strong_4hs,' ...
    'add_Q_b,omega,mult_weak_beta,mult_strong_2sqrt2a,' ...
    'gX,hX,gQ,hQ,qr_x,qr_q,abs_diff_X,abs_diff_Q,relative_residual,' ...
    'orthogonality,min_margin,all_pass'];
data = zeros(N*numel(names),numel(strfind(header,','))+1);
right = zeros(N,8);
for ik = 1:N
    k = K(ik); eta = min(1e-6,0.01/k^2);
    A = diag([1 1/k 1 1 1/k 1]); % normalized Q = I and X = A
    assert(norm(A-J*A*J,'fro')==0 && abs(cond(A)/k-1)<1e-12);
    % Compute the norms on all 36 basis matrices independently of the formulas.
    [gx,hx,gq,hq,hs] = operator_norms(A,mask);
    check_close([gx hx gq hq hs],[hypot(1,k) k s2*k max(k,k^2/2) k/s2],'maps');
    for model = 1:numel(names)
        E = zeros(n); F = zeros(n);
        if model==2 || model==3
            F = eta*G;
            if model==3, E = eta*P; end
            e = eta*double(model==3);
            d0 = eta*sqrt(double(model==3)+(1/s2+e/2)^2+1/(2*k^2));
        else
            p = 1;
            if model==4, p=0; elseif model==5, p=1/s2; end
            r = sqrt(1-p^2);
            E(3,[1 2]) = eta*[p r]/s2;
            E(4,[6 5]) = eta*[p r]/s2;
            d0 = eta*hypot(p,r/k);
        end
        crossTerm = E*A*F;
        dA = E*A + A*F + crossTerm;
        Ap = A+dA;
        assert(norm(J*E*J-E,'fro')==0 && norm(J*F*J-F,'fro')==0);
        assert(norm((I+E)*A*(I+F)-Ap,'fro')<1e-14);
        if model==3, check_close(norm(crossTerm,'fro'),eta^2/2,'cross term'); end
        d = norm(dA,'fro'); V = dA/A;
        vnorm = d0; if model>3, vnorm=eta; end
        check_close([d norm(V,'fro')],[d0 vnorm],'same perturbation');
        % Additive estimates with the exact optimal diagonal scaling for weak X.
        t = norm(V,'fro'); rankTest = norm(V,2);
        s = gx*d+hx*d^2; ca = 4*hx*s;
        assert(rankTest<1 && t<=sqrt(3/2)-1 && ca<1,'Additive test failed.');
        awx = (sqrt(6)+sqrt(3))*hypot(1,k)*d;
        awq = (2*s2+2)*k*d+(2*sqrt(3)+sqrt(6))*t;
        ax = 2*s/(1+sqrt(1-ca)); b = k*ax;
        assert(b<=1/s2,'Additive Q denominator test failed.');
        base = gq*d+hq*(d^2+ax^2); aq = (2+s2)*base; aqTight = base/(1-b);
        % Simultaneous formulas with the zero multiplier set to zero in L or R.
        W = (A*F)/A; C = E+E.'+E.'*E; H = E+W;
        S = C+W+W.'+W.'*W+C*W+W.'*C+W.'*C*W;
        en = norm(E,'fro'); e2 = norm(E,2); fn = norm(F,'fro');
        wn = norm(W,'fro'); w2 = norm(W,2); om = k*fn;
        c = 2*e2+e2^2;
        sw = e2*en+om^2+2*c*om+c*om^2;
        beta = 2*en+2*om+sw;
        a = norm(mask.*S,'fro'); cm = 2*s2*a;
        assert(beta<0.5 && cm<1 && om<sqrt(3/2)-1,'Multiplicative test failed.');
        y = s2*beta/(1+sqrt(1-2*beta));
        idx = [1 2 5 6];
        theta = s2*(norm(E(:,idx),'fro')+k*norm(F(:,idx),'fro'));
        mwq = (theta+en*om+(sw+y^2)/s2)/(1-y);
        mx = 2*a/(1+sqrt(1-cm));
        sp = e2*en+w2*wn+(2+w2)*norm(C,2)*wn;
        mq = (norm(H-mask.*(H+H.'),'fro')+e2*wn+(sp+mx^2)/s2)/(1-mx);
        % Directly check the ordering for this square family (Q = I).
        % The strict lower cone supplies the linear part of the Q change.
        low = (depth>depth.').*H;
        qLinear = s2*norm(low,'fro');
        check_close(norm(H-mask.*(H+H.'),'fro'),qLinear,'Q linear term');
        tol = 64*eps;
        assert(qLinear<=theta*(1+tol) && e2*wn<=en*om*(1+tol));
        assert(sp<=sw*(1+tol) && s2*a<=beta*(1+tol) && mx<=y*(1+tol));
        assert(mq<=mwq,'The strong multiplicative Q bound exceeds the weak bound.');
        % Independent Gram identity, evaluated without subtracting the identity.
        a0 = norm(mask.*(V+V.'+V.'*V),'fro');
        check_close(a,a0,'projected Gram correction');
        if model==2 || model==3
            % The two identical active 3-by-3 blocks are handled by two rotations.
            aa = eta/(2*k); bb = eta*(1+e/s2)/2; v0 = e/s2;
            [x,q] = rotation_changes(k,aa,bb,v0,false);
        else
            [ax0,mx0,aq0,mq0] = model_bounds(k,p,eta);
            check_close([ax mx aq mq],[ax0 mx0 aq0 mq0],'left formulas');
            [x,q] = rotation_changes(k,eta*r/s2,eta*p/s2,0,true);
        end
        if model==2
            % The separate unnormalized right-hand estimates are supplementary.
            cr = norm((mask.*(W+W.'))*A,'fro')+hs*norm(A*F,2)*norm(A*F,'fro');
            assert(norm(F,2)<1 && 4*hs*cr<1);
            xr = 2*cr/(1+sqrt(1-4*hs*cr));
            xw = (hypot(1,k)+om)*fn/(1-y); % D_n=X
            assert(xr>=x && xw>=x);
            right(ik,:) = [k eta hs cr 4*hs*cr x xw xr];
        end
        % Recompute the perturbed factors independently by both symmetry blocks.
        [Qt,Xt] = factor6(Ap);
        qrX = norm(Xt-A,'fro'); qrQ = norm(Qt-I,'fro');
        res = norm(Ap-Qt*Xt,'fro')/norm(Ap,'fro');
        orth = norm(Qt.'*Qt-I,'fro');
        assert(res<2e-13 && orth<2e-13 && norm(J*Xt*J-Xt,'fro')<2e-13);
        [Qred,Xred] = factor6(I+V);
        assert(norm(Qred-Qt,'fro')<2e-12 && norm(Xred*A-Xt,'fro')<2e-12);
        assert(max(abs([qrX-x qrQ-q]))<2e-13,'Rotation check failed.');
        assert(q<=mq && mq<=mwq,'Q ordering failed on this square family.');
        margins = [awx-x y-x awq-q mwq-q ax-x mx-x aq-q mq-q aqTight-q];
        assert(min(margins)>=0,'An exact change exceeds a bound.');
        if model<=3
            assert(ca<0.082 && cm<0.041 && b<0.041 && beta<=0.0408);
            assert(y<=2.55*k*d && mwq<=2.55*k*d && mx<=1.03*d && mq<=1.54*d);
            assert(awx>y && awq>mwq && ax>mx && aq>mq && aqTight>mq);
        end
        ii = ik+(model-1)*N;
        data(ii,:) = [model k eta d en fn norm(crossTerm,'fro') x q ...
            awx y awx/y awq mwq awq/mwq ax mx ax/mx aq mq aq/mq aqTight ...
            aqTight/mq rankTest t ca b om beta cm gx hx gq hq qrX qrQ ...
            abs(qrX-x) abs(qrQ-q) res orth min(margins) 1];
    end
end
assert(~any(isnan(data(:)) | isinf(data(:))) && all(data(:,end)==1));
isMain = data(:,1)<=3;
isPrinted = isMain & ismember(data(:,2),[1 10 100 1000 10000]);
R = data(isPrinted,:);
A1 = R(:,[1 2 3 8 11 17 9 14 20]);
B1 = R(:,[1 2 13 19 22 12 15 18 21 23]);
% Keep the original values in diagnostics.csv. Direct bounds and ratios
% are printed separately so that a large ratio cannot be read as an error.
write_csv(fullfile(out,'table1a.csv'), ...
    'model,kappa,eta,x,mult_weak_X,mult_strong_X,q,mult_weak_Q,mult_strong_Q',A1);
write_csv(fullfile(out,'table1b.csv'), ...
    ['model,kappa,add_weak_Q,add_strong_Q,add_tight_Q,ratio_weak_X,' ...
     'ratio_weak_Q,ratio_strong_X,ratio_strong_Q,ratio_tight_Q'],B1);
write_csv(fullfile(out,'diagnostics.csv'),header,data);
write_csv(fullfile(out,'right_X.csv'),'kappa,eta,h_s,c_R,test_4hcR,x,weak_X,strong_X',right);
qcheck = [data(:,[1 2 9 14 20]) data(:,20)-data(:,9) data(:,14)-data(:,20) ...
      data(:,[13 19 22 15 21 23]) min(data(:,13),data(:,22))./data(:,20) ...
      double(data(:,19)>data(:,13)) double(isPrinted) ...
      double(data(:,9)<=data(:,20) & data(:,20)<=data(:,14))];
write_csv(fullfile(out,'Q_check.csv'), ...
    ['model,kappa,q,mult_weak_Q,mult_strong_Q,strong_minus_observed,' ...
     'weak_minus_strong,add_weak_Q,add_strong_Q,add_tight_Q,ratio_weak_Q,' ...
     'ratio_strong_Q,ratio_tight_Q,best_add_over_mult_strong_Q,' ...
     'add_strong_exceeds_weak,in_paper,mult_order_ok'],qcheck);
write_tex(fullfile(out,'table1_rows.tex'),A1,B1,names);

fprintf('\nTable 1(a). Actual changes and multiplicative bounds.\n');
fprintf('Side  kappa     x            weak X       strong X        q observed          weak Q              strong Q\n');
for i=1:size(A1,1)
    fprintf('%-3s %6g  %11.4e  %11.4e  %11.4e   %18.11e   %18.11e   %18.11e\n', ...
       names{A1(i,1)},A1(i,[2 4:9]));
end
fprintf('\nTable 1(b). Additive Q bounds followed by additive / multiplicative ratios.\n');
fprintf('Side  kappa    add weak Q  add strong Q   add tight Q   ratio wX   ratio wQ   ratio sX   ratio sQ   ratio tight Q\n');
for i=1:size(B1,1)
    fprintf('%-3s %6g  %12.5e  %12.5e  %12.5e  %10.4g %10.4g %10.4g %10.4g    %10.4g\n', ...
        names{B1(i,1)},B1(i,2:10));
end
fprintf('\nMultiplicative check: q <= strong Q <= weak Q for %d of %d cases.\n',sum(qcheck(:,17)),size(data,1));
fprintf('Smallest strong Q - q = %.12e. Smallest weak Q - strong Q = %.12e.\n',...
    min(qcheck(:,6)),min(qcheck(:,7)));
fprintf('Additive strong Q exceeds additive weak Q in %d of %d displayed rows.\n',...
    sum(qcheck(isPrinted,15)),size(R,1));
fprintf('The additive bounds are separate estimates. Their order is not assumed.\n');
fprintf('Neither ratios nor bounds are sorted. Check Q_check.csv for each row.\n');
fprintf('All %d main cases and %d controls passed the bound checks.\n',sum(isMain),sum(~isMain));
fprintf('Maxima: 4*h*s = %.10g, b = %.10g, beta = %.10g, 2*sqrt(2)*a = %.10g.\n',...
    max(data(isMain,26)),max(data(isMain,27)),max(data(isMain,29)),max(data(isMain,30)));


% Vary the proportion p continuously at a fixed, ill-conditioned A.
% The columns are the exact analytic ratios. The output is independent of QR rounding.
pgrid = logspace(-6,0,121)';
curves = zeros(numel(pgrid),5);
curves(:,1) = pgrid;
for i = 1:numel(pgrid)
    for j = 1:2
        k = 100^j;
        [ax,mx,aq,mq] = model_bounds(k,pgrid(i),0.01/k^2);
        curves(i,2*j:2*j+1) = [ax/mx aq/mq];
    end
end
write_csv(fullfile(out,'figure1.csv'),'p,RX_100,RQ_100,RX_10000,RQ_10000',curves);
if makeFigure
    f = figure('Color','w','Position',[90 90 930 390],'Name','Direction of the left perturbation');
    set(f,'PaperUnits','inches','PaperSize',[10 4.5],'PaperPosition',[0 0 10 4.5]);
    for j = 1:2
        subplot(1,2,j);
        loglog(pgrid,curves(:,2*j),'-','LineWidth',1.8,'Color',[0.02 .27 .50]);
        hold on;
        loglog(pgrid,curves(:,2*j+1),'--','LineWidth',1.8,'Color',[.72 .25 .05]);
        xlim([1e-6 1]); grid on; box off;
        title(sprintf('\\kappa_2(A) = 10^{%d}',2*j));
        xlabel('Direction parameter p'); ylabel('Additive / multiplicative bound');
        key = legend({'Strong X ratio','Strong Q ratio'},'Location','northwest');
        set(key,'Box','off');
    end
    print(f,fullfile(out,'figure1.pdf'),'-dpdf','-painters');
end
fprintf('Outputs saved in %s\n',out);
end

function [ax,mx,aq,mq,mu] = model_bounds(k,p,eta)
% Stable closed forms. All arguments are real scalars.
mu = hypot(p,sqrt(1-p^2)/k);
d = eta*mu;
s = hypot(1,k)*d+k*d^2;
a = eta*sqrt(1+(1+2*p^2*(1-p^2))*eta^2/8);
assert(4*k*s<1 && 2*sqrt(2)*a<1);
ax = 2*s/(1+sqrt(1-4*k*s));
assert(k*ax<=1/sqrt(2));
mx = 2*a/(1+sqrt(1-2*sqrt(2)*a));
aq = (2+sqrt(2))*(sqrt(2)*k*d+max(k,k^2/2)*(d^2+ax^2));
mq = (sqrt(2)*eta+(eta^2/sqrt(2)+mx^2)/sqrt(2))/(1-mx);
end

function [gx,hx,gq,hq,hs] = operator_norms(X,W)
% Values on all matrix units form the columns of the four linear maps.
n = size(X,1);
GX = zeros(n*n); HX = GX; GQ = GX; HQ = GX;
for j = 1:n*n
    D = zeros(n);
    D(j) = 1;
    V = D/X;
    U = W.*(V+V.');
    H = W.*((X.'\D)/X);
    GX(:,j) = reshape(U*X,[],1);
    GQ(:,j) = reshape(V-U,[],1);
    HX(:,j) = reshape(H*X,[],1);
    HQ(:,j) = H(:);
end
gx = norm(GX,2); hx = norm(HX,2);
gq = norm(GQ,2); hq = norm(HQ,2);
indices = reshape(1:n^2,n,n).';
hs = norm((HX+HX(:,indices(:)))/2,2);
end

function [Q,X] = factor6(A)
R = flipud(eye(3));
U = [eye(3) eye(3); R -R]/sqrt(2);
B = U.'*A*U;
[Qp,Rp] = posqr(B(1:3,1:3));
[Qm,Rm] = posqr(B(4:6,4:6));
Q = U*blkdiag(Qp,Qm)*U.';
X = U*blkdiag(Rp,Rm)*U.';
end

function [Q,R] = posqr(B)
[Q,R] = qr(B,0);
d = sign(diag(R));
assert(all(d~=0),'Zero pivot in a full-rank example.');
S = diag(d);
Q = Q*S;
R = S*R;
end

function check_close(x,y,what)
assert(all(abs(x-y)<=2e-12*max(abs(y),realmin)),['Mismatch in ' what]);
end

function write_csv(name,header,rows)
fid = fopen(name,'wt');
assert(fid>=0,['Cannot write ' name]);
closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',header);
fmt = [repmat('%.17g,',1,size(rows,2)-1) '%.17g\n'];
fprintf(fid,fmt,rows.');
end

function [x,q] = rotation_changes(k,a,b,v,left)
% Stable Frobenius changes for two reflected 3-by-3 factors.
% Left block [1 0 0;0 1/k 0;b a/k 1].
% R and LR block [1 0 0;a 1/k 0;b 0 1+v].
u = hypot(1,b); w = hypot(u,a);
du = b^2/(u+1); dw = (a^2+b^2)/(w+1); wu = a^2/(w+u);
if left
    dx = [du b*a/(k*u) b/u wu/(k*u) a/(u*w) -dw/w];
else
    dx = [dw a/(k*w) b*(1+v)/w -wu/(k*w) -a*b*(1+v)/(u*w) (v-du)/u];
end
x = sqrt(2)*norm(dx);
q = 2*sqrt(dw/w+wu/w+du/u);
end


function write_tex(name,A,B,names)
fid = fopen(name,'wt');
assert(fid>=0,['Cannot write ' name]);
closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%% Panel (a): changes and multiplicative bounds.\n');
for j = 1:size(A,1)
    t = A(j,:);
    if j>1 && t(1)~=A(j-1,1), fprintf(fid,'%s\n','\midrule'); end
    fprintf(fid,'%s & %d & %s & %s & %s & %s & %s & %s %s\n',...
        names{t(1)},t(2),scinum(t(4),3),scinum(t(5),3),scinum(t(6),3),...
        scinum(t(7),11),scinum(t(8),11),scinum(t(9),11),'\\');
end
fprintf(fid,'%% Panel (b): additive Q bounds and bound ratios.\n');
for j = 1:size(B,1)
    t = B(j,:);
    if j>1 && t(1)~=B(j-1,1), fprintf(fid,'%s\n','\midrule'); end
    tightRatio = sprintf('%.2f',t(10));
    if abs(t(10)-1)<0.005, tightRatio=sprintf('%.6f',t(10)); end
    fprintf(fid,'%s & %d & %s & %s & %s & %.2f & %.2f & %.2f & %.2f & %s %s\n',...
        names{t(1)},t(2),scinum(t(3),3),scinum(t(4),3),scinum(t(5),3),...
        t(6),t(7),t(8),t(9),tightRatio,'\\');
end
end

function s = scinum(x,places)
if places==11, a=sprintf('%.11e',x); else, a=sprintf('%.3e',x); end
i = strfind(a,'e');
s = sprintf('\\e{%s}{%d}',a(1:i-1),str2double(a(i+1:end)));
end
