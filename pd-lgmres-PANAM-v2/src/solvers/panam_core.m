function [x,lastcycle,time,logres,stats] = panam_core(A,b,m,l,adaptive,alpha,delta,itermax,tol)
% Full restart cycles, MGS, Givens, newest-first augmentation.
% Legacy itermax includes the initial residual; lastcycle retains that API.
t0=tic; n=size(A,1); assert(size(A,2)==n && isequal(size(b),[n,1]));
assert(norm(b)>0 && itermax>=2 && m>=1 && l>=0 && m+l<=n);
x=zeros(n,1); r=b; res=zeros(itermax,1); res(1)=norm(b); logres=res; logres(1)=1;
initial=m; Z=zeros(n,0); mh=zeros(itermax-1,1); ah=mh; status='NC'; J=0;
for k=1:itermax-1
    if adaptive && k>1
        p=pdrule(m,initial,1,res,k,1,n-1,alpha,delta); m=p(1); initial=p(2);
    end
    d=size(Z,2); m=min(m,n-d); s=m+d; mh(k)=m; ah(k)=d;
    V=zeros(n,s+1); U=zeros(n,s); H=zeros(s+1,s); V(:,1)=r/norm(r);
    q=s;
    for j=1:s
        if j<=m, U(:,j)=V(:,j); else, U(:,j)=Z(:,d-(j-m)+1); end
        w=A*U(:,j);
        for i=1:j
            H(i,j)=V(:,i)'*w; w=w-H(i,j)*V(:,i);
        end
        H(j+1,j)=norm(w);
        if H(j+1,j)==0, q=j; break; end
        V(:,j+1)=w/H(j+1,j);
    end
    H=H(1:q+1,1:q); g=zeros(q+1,1); g(1)=norm(r);
    for j=1:q
        a=H(j,j); c=H(j+1,j); h=hypot(a,c);
        if h==0, continue; end
        G=[a/h,c/h;-c/h,a/h]; H(j:j+1,j:q)=G*H(j:j+1,j:q); g(j:j+1)=G*g(j:j+1);
    end
    R=H(1:q,:);
    if any(diag(R)==0), y=pinv(H)*g; else, y=R\g(1:q); end
    dx=U(:,1:q)*y; x=x+dx; r=b-A*x; J=k;
    res(k+1)=norm(r); logres(k+1)=res(k+1)/res(1);
    if ~isfinite(logres(k+1)), status='FAIL'; break; end
    if logres(k+1)<=tol, status='OK'; break; end
    if l>0, Z=[Z,dx]; Z=Z(:,max(1,size(Z,2)-l+1):end); end
end
lastcycle=J+1; logres=logres(1:lastcycle);
stats=struct('cycles',J,'restart_history',mh(1:J),'augmentation_history',ah(1:J),'status',status,'converged',strcmp(status,'OK'));
time=toc(t0);
end
