function [x,lastcycle,time,logres,stats] = PD_LGMRES(A,b,m,l,alpha,delta,itermax,tolerance)
[x,lastcycle,time,logres,stats] = panam_core(A,b,m,l,true,alpha,delta,itermax,tolerance);
end
