function [x,lastcycle,time,logres,stats] = gmres_m(A,b,m,itermax,tolerance)
[x,lastcycle,time,logres,stats] = panam_core(A,b,m,0,false,0,0,itermax,tolerance);
end
