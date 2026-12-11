function [x,lastcycle,time,logres,stats] = PD_GMRES_m_1(A,b,m,alpha,delta,itermax,tolerance)
[x,lastcycle,time,logres,stats] = panam_core(A,b,m,0,true,alpha,delta,itermax,tolerance);
end
