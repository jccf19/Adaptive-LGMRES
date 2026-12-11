function test_panam()
setup_paths(); A=spdiags([-ones(60,1),4*ones(60,1),-ones(60,1)],-1:1,60,60); b=(1:60)';
for j=1:4
 switch j
 case 1, [x,k,~,h,s]=gmres_m(A,b,30,1000,1e-9);
 case 2, [x,k,~,h,s]=lgmres(A,b,28,2,1000,1e-9);
 case 3, [x,k,~,h,s]=PD_GMRES_m_1(A,b,30,2,.8,1000,1e-9);
 case 4, [x,k,~,h,s]=PD_LGMRES(A,b,28,2,2,.8,1000,1e-9);
 end
 assert(s.converged && norm(b-A*x)/norm(b)<=1e-9); assert(k==numel(h) && s.cycles==k-1 && numel(s.restart_history)==k-1);
end
[x,k,~,~,s]=gmres_m(speye(40),ones(40,1),30,1000,1e-9); assert(s.converged && k==2 && norm(x-1)<1e-8);
fprintf('PANAM smoke tests passed\n');
end
