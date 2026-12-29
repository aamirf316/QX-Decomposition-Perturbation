function result = check_section4(folder)
%CHECK_SECTION4 Compare numerical outputs with the printed SIMAX Section 4.
%   check_section4               checks the packaged reference files only
%   p = run_laa(false);          optionally regenerate the full set of results
%   s = check_section4(p);       compare the new run with the same printed copy
% This function reads only. It does not replace a table or run an experiment.
root = fileparts(mfilename('fullpath'));
if nargin == 0 || isempty(folder)
    folder = fullfile(root,'reference');
end
paper = fullfile(root,'paper');
files = {'table1a','table1b','table2','table3','table4','table5'};
nkeys = [3 2 3 6 2 2];
ndiff = 0; total = 0;
for k = 1:numel(files)
    name = files{k}; A = numbers(folder,name);
    target = load(fullfile(paper,[name '.txt']),'-ascii');
    radius = load(fullfile(paper,[name '_radius.txt']),'-ascii');
    assert(isequal(size(A),size(target)),'Wrong size for %s.',name);
    ids = 1:nkeys(k); j = (nkeys(k)+1):size(A,2);
    assert(all(abs(A(:,ids)-target(:,ids)) <= 12*eps(abs(target(:,ids))),'all'), ...
        'Row order or input parameter changed in %s.',name);
    V = A(:,j); P = target(:,j);
    assert(all(isfinite(V),'all') && isequal(size(V),size(radius)), ...
        'Nonfinite value or wrong dimensions in %s.',name);
    bad = abs(V-P) > radius+8*eps(abs(P));
    [ii,jj] = find(bad);
    for t = 1:numel(ii)
        i = ii(t); u = jj(t);
        fprintf('%s row %d, CSV column %d, printed %.12g, read %.17g\n', ...
            name,i,j(u),P(i,u),V(i,u));
    end
    fprintf('%s   %d of %d results agree at printed precision.\n', ...
        name,numel(bad)-nnz(bad),numel(bad));
    ndiff = ndiff+nnz(bad); total = total+numel(bad);
end
assert(total==354,'Unexpected table coverage.');
G = numbers(folder,'figure1');
P = load(fullfile(paper,'figure1.txt'),'-ascii');
assert(isequal(size(G),[121,5]) && all(isfinite(G),'all') && all(G>0,'all'));
ok = abs(G-P) <= 0.5*10.^(floor(log10(abs(P)))-9)+8*eps(abs(P));
matched = nnz(ok(:,1) & ok(:,2:end));
fprintf('Figure 1   %d of 484 plotted points match, including the p grid.\n',matched);
result.resultCells = total;
result.differentCells = ndiff;
result.matchingPoints = matched;
result.allPrintedMatch = (ndiff==0 && matched==484);
A = numbers(folder,'table1a'); B = numbers(folder,'table1b');
assert(all(A(:,4)<=A(:,6) & A(:,6)<=A(:,5)));
assert(all(A(:,7)<=A(:,9) & A(:,9)<=A(:,8)));
assert(all(B(:,6:10)>1,'all'));
d = numbers(folder,'diagnostics');
d = d(d(:,1)<=3 & ismember(d(:,2),[1 10 100 1000 10000]),:);
assert(isequal(size(d),[15,42]) && all(d(:,end)==1));
assert(all(d(:,24)<1 & d(:,25)<=sqrt(1.5)-1 & d(:,26)<1 & ...
    d(:,27)<=1/sqrt(2) & d(:,29)<0.5 & d(:,30)<1));
fprintf('Example 4.1   q <= strong Q <= weak Q in all printed comparisons.\n');
fprintf('  Strong additive Q exceeds weak additive Q in %d rows.\n',nnz(B(:,4)>B(:,3)));
fprintf('  Maximum 4*hX*s %.10g, b %.10g, beta %.10g, 2*sqrt(2)*a %.10g.\n', ...
    max(d(:,26)),max(d(:,27)),max(d(:,29)),max(d(:,30)));
P = numbers(folder,'prediction');
assert(isequal(P(:,11),[1;1;0;0]));
assert(all(isfinite(P(1:2,[6 10 12 13])),'all') && all(isnan(P(3:4,[6 10 12 13])),'all'));
assert(all(P(:,4)<=P(:,5) & P(:,7)<=P(:,8) & P(:,3)<=P(:,5)));
assert(all(abs(P(1:2,12:13)-P(1:2,[6 10])./P(1:2,[5 8]))<1e-8,'all'));
fprintf('Example 4.2   Strong ratios available at sigma = 0.1 and 0.001.\n');
L = numbers(folder,'table2'); R = numbers(folder,'table3');
assert(all(L(:,6)<=min(L(:,7:9),[],2) & L(:,10)<=min(L(:,[9 11 12]),[],2)));
ex = 100*(L(:,8)./L(:,6)-1); eq = 100*(L(5:8,12)./L(5:8,10)-1);
fprintf('Example 4.3   Strong Y excess %.6f to %.6f percent.\n',min(ex),max(ex));
fprintf('  Thermal strong Q excess %.6f to %.6f percent.\n',min(eq),max(eq));
margins = [R(:,9)-R(:,7) R(:,12)-R(:,10)];
fprintf('Example 4.4   Smallest recorded strong-minus-observed margins Y %.7e and Q %.7e.\n', ...
    min(margins(:,1)),min(margins(:,2)));
assert(all(R(:,7)<=R(:,8) & R(:,10)<=R(:,11)));
if any(margins<0,'all')
    warning('A signed margin is negative. Inspect the unrounded data and precision.');
end
result.table3Margins = margins;
C = numbers(folder,'composition'); X = numbers(folder,'right_collocation');
assert(C(3)<=C(4) && C(5)<=C(6) && all(X(:,2)<=X(:,4)));
fprintf('  Joint Y bound is %.4f percent smaller than the successive bound.\n', ...
    100*(1-R(3,9)/C(4)));
D = numbers(folder,'derivatives'); S = numbers(folder,'small_orders');
T = numbers(folder,'table4');
for a = {D,S}
    V = a{1};
    gaps = abs(V(:,4:5)-V(:,6:7));
    assert(all(abs(gaps-V(:,8:9)) <= 16*eps(max(1,abs(V(:,4:5)))),'all'));
end
for i = 1:5
    J = D(3*i-2:3*i,:);
    assert(all(J(:,1:2)==T(i,1:2),'all') && all(J(:,3)==(1:3)'));
    assert(max(abs(J(1,4:5)-sqrt(2)))<1e-12);
    assert(abs(hypot(sqrt(2),T(i,3))-T(i,4))<1e-12);
    assert(abs(hypot(sqrt(2),T(i,5))-T(i,7))<1e-12 && T(i,6)<=T(i,7));
    assert(abs(T(i,8)-max(J(:,8:9),[],'all'))<1e-15);
end
fprintf('Example 4.5   Max absolute FD gap %.7e, small orders %.7e.\n', ...
    max(T(:,8)),max(S(:,8:9),[],'all'));
Z = numbers(folder,'table5'); X13 = numbers(folder,'entry_X13');
gaps = abs(Z(:,3)-Z(:,4))./Z(:,3);
assert(all(abs(gaps-Z(:,5))<5e-15));
assert(abs(X13(1)/X13(2)-Z(6,3))<1e-7);
fprintf('Example 4.6   Componentwise X %.10f, max relative FD gap %.7e.\n', ...
    X13(1)/X13(2),max(gaps));
if ~result.allPrintedMatch
    fprintf('Review the differing cells. Tiny FD gaps can change between runs.\n');
end
end

function M = numbers(folder,stem)
p = fullfile(folder,[stem '.csv']);
fid = fopen(p,'rt');
assert(fid>=0,'Missing or unreadable file %s',p);
c = onCleanup(@() fclose(fid));
header = fgetl(fid);
width = nnz(header==',')+1;
data = textscan(fid,repmat('%f',1,width),'Delimiter',',','CollectOutput',true);
M = data{1};
assert(~isempty(M) && size(M,2)==width,'Incomplete data in %s',p);
end
