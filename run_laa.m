function out = run_laa(makeFigure)
%RUN_LAA  Reproduce the five tables, figure and examples in QX-LAA-Final.
%   run_laa;        % all results, including the figure
%   run_laa(false); % all numerical results, no graphics
% For the comparison alone use run_qx_check; instead.
% Keep private/ beside this function. No input data or toolboxes are needed.
if nargin<1, makeFigure=true; end
out=fullfile(pwd,'qx_check_results');
run_qx_check(makeFigure);
rotationExample(out);
predictionExample(out);
backwardCases(out);
otherCases(out);
sensitivityCases(out);
fprintf('\nAll five tables and checks completed. Files are in %s\n',out);
end

function rotationExample(out)
% Introduction. Compute the two angles from the normalized QX factors.
e=eye(3); u=(e(:,1)+e(:,3))/sqrt(2); Z=e(:,2)*u'; t=1e-3;
rows=zeros(3,6); values=[0.1 1 10];
for i=1:numel(values)
    a=values(i); A=diag([a 1 a]); H=e+t*Z;
    [QL,~]=qx_cs(H*A); [QR,~]=qx_cs(A*H);
    L=(e(:,2)'*QL*u)/(u'*QL*u); R=(e(:,2)'*QR*u)/(u'*QR*u);
    assert(max(abs([L-t R-t/a]))<1e-13);
    rows(i,:)=[a t L t R t/a];
end
put(out,'rotation','a,t,tan_left,expected_left,tan_right,expected_right',rows);
end

function predictionExample(out)
% Weighted forward-backward prediction. Only compare admissible bounds.
t=(0:35)'; levels=[1e-1 1e-3 1e-5 1e-7]; rows=zeros(4,13);
for k=1:numel(levels)
    sigma=levels(k);
    y=cos(0.2*pi*t)+cos(0.23*pi*t+0.4)+0.5*cos(0.6*pi*t+1)+sigma*sin(2.3*t.^2);
    T=zeros(24,12);
    for i=1:24, T(i,:)=y(i+11:-1:i)'; end
    A=csym([T;rot90(T,2)]); [Q,X]=qx_cs(A);
    w=1e-6*cos(pi*(0:47)'/47).^2;
    E=diag((w+flipud(w))/2);
    b=bounds_left(Q,E); ad=bounds_additive(Q,X,E*A);
    [ty,tx,tq]=exact_change(Q,X,E,[]);
    pass=all(isfinite([ad.aX1 ad.aQ1 ad.aX2 ad.aQ2]));
    assert(pass==(k<=2) && b.cond_strong && b.cond_weak);
    ratios=[NaN NaN];
    if pass, ratios=[ad.aX2/b.Y_strong ad.aQ2/b.Q_strong]; end
    rows(k,:)=[sigma cond(A) tx ty b.Y_strong ad.aX2 tq b.Q_strong ...
               ad.aQ1 ad.aQ2 double(pass) ratios];
end
put(out,'prediction','sigma,kappa,Xrel,Y,strongY,aXs,Q,strongQ,aQw,aQs,additive_pass,RX,RQ',rows);
end

function backwardCases(out)
% Table 2. The two groups use friction and temperature, respectively.
sizes=[33 70;37 73;40 82;46 95]; rows=zeros(8,12);
for i=1:4
    md=kramers_matrices(sizes(i,1),sizes(i,2),0.5);
    A=md.Ab; [Q,X]=qx_cs(A); [m,n]=size(A);
    for kind=1:2
        if kind==1
            E=diag(1./(1+1e-3*cos(pi*md.y))-1);
        else
            dA=csym(diag(1./md.gamma(md.y))*md.B(0.5*(1+1e-5)))-A;
            E=csym(dA*pinv(A));
        end
        b=bounds_left(Q,E); [ty,~,tq]=exact_change(Q,X,E,[]);
        cl=chang_li_blockwise(A,E);
        assert(isfinite(cl) && max(ty,tq)<=cl+1e-13);
        checkBounds(ty,tq,b);
        rows(i+4*(kind-1),:)=[m n kind cond(A) norm(E,'fro') ty ...
            b.Y_weak b.Y_strong cl tq b.Q_weak b.Q_strong];
    end
end
put(out,'table2','m,n,kind,kappa,E,Y,weakY,strongY,CL,Q,weakQ,strongQ',rows);
end

function otherCases(out)
% Table 3. Model 2 is right, 3 is simultaneous. Matrix 1 is forward, 2 backward.
rows=zeros(4,12); right=zeros(2,4);
for N=[40 41]
    tau=1e-9; md=kramers_matrices(N,[],0.5); A=md.Af; [Q,X]=qx_cs(A);
    dA=csym(md.C(0.5*(1+tau))*diag(1./md.gamma(md.xi)))-A;
    F=csym(A\dA); b=bounds_right(X,F,HXs_norm(X));
    [ty,tx,tq]=exact_change(Q,X,[],F);
    checkBounds(ty,tq,b);
    assert(b.cond_strongX && tx<=b.X_strong/norm(X)+1e-13);
    rows(N-39,:)=[2 1 N-1 N-1 tau 0 ty b.Y_weak b.Y_strong tq b.Q_weak b.Q_strong];
    right(N-39,:)=[N-1 tx b.X_weak_rel b.X_strong/norm(X)];
end
for matrix=1:2
    if matrix==1
        tau=1e-7; ep=1e-7; md=kramers_matrices(40,81,0.5); A=md.Af;
        C=A*diag(md.gamma(md.xi));
        dC=(csym(md.C(0.5*(1+tau))*diag(1./md.gamma(md.xi)))-A)*diag(md.gamma(md.xi));
        E=csym(dC*pinv(C)); F=diag(1./(1+ep*cos(pi*md.xi))-1);
    else
        tau=1e-9; ep=1e-5; md=kramers_matrices(41,[],0.5); A=md.Ab;
        E=diag(1./(1+ep*cos(pi*md.y))-1);
        dA=csym(diag(1./md.gamma(md.y))*md.B(0.5*(1+tau)))-A; F=csym(A\dA);
    end
    [m,n]=size(A); [Q,X]=qx_cs(A); b=bounds_twosided(Q,X,E,F);
    [ty,~,tq]=exact_change(Q,X,E,F); checkBounds(ty,tq,b);
    assert(norm(E*A*F,'fro')>0);
    rows(2+matrix,:)=[3 matrix m n tau ep ty b.Y_weak b.Y_strong tq b.Q_weak b.Q_strong];
    if matrix==1
        bl=bounds_left(Q,E); [~,XL]=qx_cs((eye(m)+E)*A); W=XL*F/XL;
        rr=lyap_root(norm(upx(W+W'+W'*W),'fro'),1/sqrt(2));
        comp=bl.Y_strong+rr+bl.Y_strong*rr;
        assert(isfinite(comp) && all(1+diag(F)>0) && tq<=bl.Q_strong+1e-13);
        put(out,'composition','m,n,Y,successive_Y,Q,diagonal_Q',[m n ty comp tq bl.Q_strong]);
    end
end
put(out,'right_collocation','n,Xrel,weakX,strongX',right);
put(out,'table3','model,matrix,m,n,tau,eps,Y,weakY,strongY,Q,weakQ,strongQ',rows);
end

function checkBounds(y,q,b)
B=[b.Y_weak b.Y_strong b.Q_weak b.Q_strong];
assert(all(isfinite(B)) && all([y y q q]<=B+1e-13),'Check the finite estimates.');
end

function sensitivityCases(out)
% Tables 4 and 5. Every FD column uses two independent factorizations.
sizes=[8 4;9 4;8 5;9 5;5 5;1 1;2 1;2 2;3 1;4 2];
rows=zeros(5,8); details=zeros(30,9);
for i=1:size(sizes,1)
    m=sizes(i,1); n=sizes(i,2);
    for k=1:3
        test=condition_test(m,n,k);
        details(3*i-3+k,:)=[m n k test.pred test.fd test.gap];
    end
    d=details(3*i-2:3*i,:);
    if i<=5
        upper=hypot(d(1,5),d(2,5));
        rows(i,:)=[m n d(2,4) d(3,4) d(2,5) d(3,5) upper max(max(d(:,8:9)))];
        assert(abs(hypot(d(1,4),d(2,4))-d(3,4))<1e-12 && d(3,5)<=upper+1e-12);
    end
end
put(out,'table4','m,n,RQ,LRQ,RX,LRX,upperX,maxgap',rows);
hdr='m,n,model,Q,X,fdQ,fdX,gapQ,gapX';
put(out,'derivatives',hdr,details(1:15,:));
put(out,'small_orders',hdr,details(16:end,:));
[v,entry]=condition_test(9,5,4);
assert(abs(entry(3)-v(2,3))<1e-7);
weights=zeros(6,5);
for k=1:2
    for j=1:3
        a=v(k,j); fd=v(k,j+3);
        weights(3*(k-1)+j,:)=[k j a fd abs(a-fd)/a];
    end
end
put(out,'table5','factor,measure,analytic,FD,relativegap',weights);
put(out,'entry_X13','absolute_row_sum,absolute_entry,condition_number',entry);
end

function put(out,name,header,M)
assert(1+sum(header==',')==size(M,2));
fid=fopen(fullfile(out,[name '.csv']),'wt'); assert(fid>=0,'Cannot open output file.');
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',header);
fprintf(fid,[repmat('%.17g,',1,size(M,2)-1) '%.17g\n'],M.');
if strncmp(name,'table',5)
    fprintf('\n%s\n%s\n',name,header);
    fprintf([repmat('%.9e,',1,size(M,2)-1) '%.9e\n'],M.');
end
end
