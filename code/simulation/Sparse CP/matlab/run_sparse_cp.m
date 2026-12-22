function run_sparse_cp(p)
% Fit one shared input, with dimensions feature x time x subject.
% Serial adaptation of the Figure 1 driver. All starts are seeded separately.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'tensor_toolbox-v3.8'),'-begin');
assert(strcmp(which('sparse_cp_bic'),fullfile(root,'sparse_cp_bic.m')));
fid = fopen(fullfile(root,'input.bin'),'r','ieee-le');
assert(fid >= 0);
M = fread(fid,[40*p 100],'double=>double');
fclose(fid);
assert(isequal(size(M),[40*p 100]) && all(isfinite(M),'all'));
T = permute(reshape(M,[40 p 100]),[2 1 3]);
assert(T(min(17,p),19,37)==M((min(17,p)-1)*40+19,37));
X = tensor(T);
nt = numel(T);
A = zeros(p,4); H = zeros(40,4); C = zeros(100,4); weights = zeros(4,1);
selected = zeros(4,10);
search = [];
maxit = 500; maxsweeps = 3; starts = 8;
for r = 1:4
    fprintf('Sparse CP rank %d of 4\n',r);
    init_results = cell(starts,1);
    for q = 1:starts
        rng(710000+100*r+q,'twister');
        a = randn(p,1); a = a/norm(a);
        b = randn(40,1); b = b/norm(b);
        c = randn(100,1); c = c/norm(c);
        init_results{q} = allen_candidate(X,[0 0 0],{a,b,c},'u',maxit);
    end
    ds = cellfun(@(f)f.d,init_results);
    [~,qbest] = max(ds);
    initial = init_results{qbest}.B;
    z1 = double(ttv(X,initial{2},2))*initial{3};
    z2 = double(ttv(X,initial{1},1))*initial{3};
    z3 = double(ttv(X,initial{1},1))'*initial{2};
    fractions = [0 logspace(-4,log10(.99),60) 1.01];
    grids = {max(abs(z1))*fractions,max(abs(z2))*fractions,max(abs(z3))*fractions};
    lambda = [0 0 0];
    for sweep = 1:maxsweeps
        previous = lambda;
        for j = 1:3
            N = numel(grids{j});
            fits = cell(N,1); rows = zeros(N,13);
            current = lambda; mode = char('u'+j-1);
            for q = 1:N
                l = current; l(j) = grids{j}(q);
                f = allen_candidate(X,l,initial,mode,maxit);
                fits{q} = f;
                rows(q,:) = [r sweep j q l f.bic f.nonzeros f.fixed_point_delta f.d];
            end
            [~,winner] = min(rows(:,8));
            best = fits{winner};
            lambda = best.lambda;
            search = [search;rows]; %#ok<AGROW>
        end
        if isequal(previous,lambda), break; end
    end
    A(:,r) = best.B{1}; H(:,r) = best.B{2}; C(:,r) = best.B{3}; weights(r) = best.d;
    residual = X-full(ktensor(best.d,best.B{1},best.B{2},best.B{3}));
    ss = sum(double(residual).^2,'all');
    independent_bic = log(ss/nt)+log(nt)/nt*nnz(best.B{3});
    assert(abs(independent_bic-best.bic)<1e-10);
    for j = 1:3
        assert(abs(norm(best.B{j})-1)<1e-10 || norm(best.B{j})==0);
    end
    selected(r,:) = [r lambda best.nonzeros best.fixed_point_delta sweep best.d];
    assert(best.d>=0 && all(isfinite(selected(r,:))));
    X = residual;
end
writematrix(A,fullfile(root,'feature.csv'));
writematrix(H,fullfile(root,'time.csv'));
writematrix(C,fullfile(root,'subject.csv'));
writematrix(weights,fullfile(root,'weights.csv'));
writematrix(selected,fullfile(root,'selected.csv'));
writematrix(search,fullfile(root,'search.csv'));
fid = fopen(fullfile(root,'matlab_version.txt'),'w');
assert(fid >= 0);
fprintf(fid,'%s\n',version);
fclose(fid);
end
