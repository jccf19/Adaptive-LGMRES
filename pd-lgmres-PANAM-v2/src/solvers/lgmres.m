function [x,lastcycle,time,logres,stats] = lgmres(A,b,m,l,itermax,tolerance)
[x,lastcycle,time,logres,stats] = panam_core(A,b,m,l,false,0,0,itermax,tolerance);
end
