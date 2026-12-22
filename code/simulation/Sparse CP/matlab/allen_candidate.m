function out=allen_candidate(X,lambda,initial,mode,maxit)
% The numerical solver and mode-specific BIC below are the unmodified author code.
[u,v,w,d,~,bic,~]=sparse_cp_bic(X,1,lambda(1),lambda(2),lambda(3),mode,0,...
 initial{1},initial{2},initial{3},0,0,0,maxit);
assert(all(isfinite([u;v;w;d])) && isfinite(bic));
B={u,v,w};delta=zeros(1,3);
for j=1:3
 if j==1,z=double(ttv(X,v,2))*w;end
 if j==2,z=double(ttv(X,u,1))*w;end
 if j==3,z=double(ttv(X,u,1))'*v;end
 a=soft_thr(z,lambda(j),0);if norm(a)>0,a=a/norm(a);end
 delta(j)=norm(a-B{j});
end
out=struct('B',{B},'d',d,'bic',bic,'lambda',lambda,'fixed_point_delta',max(delta),...
 'nonzeros',[nnz(u),nnz(v),nnz(w)]);
end
