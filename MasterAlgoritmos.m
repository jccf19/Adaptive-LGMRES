%%modificado por jccf 8 de enero de 2026
clear all
clc
inicio=tic;         %Control de tiempo de ejecucion



%% Carga de matrices
load raefsky2.mat;
%load cavity05.mat;


A=Problem.A;
b=Problem.b;
[ss,n]=size (A);
%%  If it does not have a left vector b
%   b=ones(ss,1);
%   bmax=max(max(A));
%   bmin=min(min(A));
%   b=bmin*ones(n,1)+(bmax-bmin)*rand(n,1);
Name_Matrix= 'Raefsky2';
sol=[];   %GMRES(m,l)
sol1=[];   %PD-GMRES(m,l)
sol2=[];  %PD_full_Lgmres
sol3=[];  %PD_ALgmres
%_______________________________________________________________________________
%% Parameters of PD rule
       alpha=2; %
       delta=0.8; %
       opts_tol=1e-9;
       itermax=1000;

% PRECONDICIONADORES
%     [L,U] = ilu(A);
%     [L,U] = ilu(A,struct('type','ilutp','droptol',1e-6));
%     M=L*U;
%     A=M\A; b=M\b;
%_______________________________________________________________________________

p=1;
for c=1:1
%% GMRES(m)
%    for i=1:p
%         color_gmres='b.-';
%         m=30;
%         [time,logres_gmres]=gmres_m(A,b,m,itermax);
%         sol1(size(sol1,1)+1,:)= [time];
%      end
%_______________________________________________________________________________
%% LGMRES(m,l)
%      for i=1:p
         color_lgmres='k--+';
          mL=27;
          lL=3;
          [LGMRES_logres,LGMRES_tiempoC]=lgmres(A,b,mL,lL,itermax);
          sol(size(sol,1)+1,:)= [LGMRES_tiempoC];
%      end
%
%_______________________________________________________________________________
%% GMRES-E(m,d)
%      for i=1:p
%           color_gmrese='r';
%           mE=28;
%           dE=2;
%          [time,logres_gmrese]=GMRES_E(A,b,mE,dE,itermax);
%           sol3(size(sol3,1)+1,:)= [time];
%      end
%%
%_______________________________________________________________________________
%% LGMRES-E(m,d,l)
%     for i=1:p
%           color_lgmrese='c';
%           mLE=27;
%           dLE=2;
%           lLE=1;
%           [time, logres_lgmrese]=LGMRES_E_v2(A,b,mLE, lLE, dLE,itermax);
%           sol4(size(sol4,1)+1,:)= [time];
%      end
%%
%_______________________________________________________________________________
%% A-PD-LGMRES-E(m,d,l)
%     for i=1:p
%        color_pd_lgmrese='m';
%        mApd=28;
%        dApd=2;
%        lApd=2;
%        e=[0.01 0.03 0.05 0.1 0.15 0.2 0];
%%          e=[0.2 0];
%%         e=[0 1e-6 1e-3 0.01 0.1];
%%         epsilon=e(1,c);
%%        epsilon=0.01;
%        [time, logres_pd_lgmrese]=Adaptive_PD_lgmres_e(A,b,itermax,alpha,delta,mApd,dApd,lApd, epsilon);
%         for i=1:p
%
%        color_pd_lgmrese='m';
%        mApd=28;
%        dApd=2;
%        lApd=2;
%        e=[0.01 0.03 0.05 0.1 0.15 0.2 0];
%          e=[0.2 0];
%         e=[0 1e-6 1e-3 0.01 0.1];
%         epsilon=e(1,c);
%        epsilon=0.01;
%        [time, logres_pd_lgmrese]=Adaptive_PD_lgmres_e(A,b,itermax,alpha,delta,mApd,dApd,lApd, epsilon);
%        sol5(size(sol5,1)+1,:)= [time];
%     e  sol5(size(sol5,1)+1,:)= [time];
%     end
%%
##%% SLGMRES-E-s(m,d,l)
##    for i=1:p
##
##          color_slgmrese='c+:';
##          mLE=28;
##          dLE=2;
##          lLE=2;
##%         e=[0.03 0.05];
##    %    e=[0 1e-6 1e-3 0.01 0.03 0.05 0.1];
##%         e=[0.01];
##%          epsilon=e(1,c);
##         epsilon=0.01;
##          [time, logres_slgmrese]=Adaptive_lgmres_e_switch(A,b,mLE, lLE, dLE,itermax,epsilon);
##          sol6(size(sol6,1)+1,:)= time;
##     end
##%%
##%%       %PD-GMRES(m)
##      for i=1:p
         color_pd_gmres='c--*';
         mPD=27;
##         %alpha=2;
         [pdg_time, logres_pd_gmres]=PD_GMRES(A,b, mPD, alpha, delta,itermax);
        sol1(size(sol1,1)+1,:)= [pdg_time];
##     end
%_______________________________________________________________________________
%%    %PD-ful_LGMRES(m,l) version CILAMACE 2025

        color_pd_lgmres='m--*';
         mPD=27;
          lL = 3;
         [pd_full_Lgmres_logres,tiempoC]=PD_full_Lgmres(A,b, mPD, lL, alpha, delta,itermax)
         sol2(size(sol2,1)+1,:)= [tiempoC];


%%    %PD-ALGMRES(m,l) version Nwe article 2026

         color_pd_Algmres='b--*';
         mPD=27;
          lL = 3;
         [PD_ALgmres_logres,tiempoC,ciclos]=PD_ALgmres(A,b, mPD, lL, alpha, delta,itermax)
         sol3(size(sol3,1)+1,:)= [tiempoC];


end

%ciclos
%tiempototal=cputime - inicio     %Imprime tiempo de ejecucion
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%figure(1)
% subplot(1,1,1);
% xlabel('Number of restart cycles');ylabel('||r_m^{(j)}||/||r_{0}||');
%
% %['GMRES(30); cycle= ', num2str(sol(1,1)),'; t= ', num2str(sol(1,2)),' s.'], ...
%
%  legend(['GMRES(30); cycle= ', num2str(sol(1,1)),'; t= ', num2str(sol(1,2)),' s.'], ...
%  ['LGMRES(28,2); cycle= ', num2str(sol1(1,1)),'; t= ', num2str(sol1(1,2)),' s.'], ...
%  ['GMRES-E(28,2); cycle= ', num2str(sol2(1,1)),'; t= ', num2str(sol2(1,2)),' s.'], ...
%  ['LGMRES-E(27,2,1); cycle= ', num2str(sol3(1,1)),'; t= ', num2str(sol3(1,2)),' s.'], ...
%  ['A-SLGMRES-E(28,2,2); cycle= ', num2str(sol4(1,1)),'; t= ', num2str(sol4(1,2)),' s.'],'Location','SouthOutside');

% legend(['GMRES-E(26,8); cycle= ', num2str(sol2(1,1)),'; t= ', num2str(sol2(1,2)),' s.'], ...
%  ['SLGMRES-E(26,8,2); cycle= ', num2str(sol5(1,1)),'; t= ', num2str(sol5(1,2)),' s.'],'Location','SouthOutside');



 %hold on
% subplot(2,1,2);
% xlabel('Number of restart cycles'); ylabel('m, restart parameter')
%  legend(['A-SLGMRES-E(28,2,2); last cycle= ', num2str(sol4(1,1)),'; t= ', num2str(sol4(1,2)),'sec.'], ...
%['SLGMRES-E(28,2,2); last cycle= ', num2str(sol5(1,1)),'; t= ', num2str(sol5(1,2)),'sec.'],...
%['PD-GMRES(30); cycle= ', num2str(sol6(1,1)),'; t= ', num2str(sol6(1,2)),'s.'],'Location','SouthOutside');
%hold on
% legend(['LGMRES(28,2); last cycle= ', num2str(sol1(1,1)),'; t= ', num2str(sol1(1,2)),'sec.'], ...
% ['GMRES-E(28,2); last cycle= ', num2str(sol2(1,1)),'; t= ', num2str(sol2(1,2)),'sec.'], ...
% ['LGMRES-E(27,2,1); last cycle= ', num2str(sol4(1,1)),'; t= ', num2str(sol4(1,2)),'sec.'], ...
% ['Adaptive-SLGMRES-E(28,2,2); last cycle= ', num2str(sol3(1,1)),'; t= ', num2str(sol3(1,2)),'sec.'],'Location','SouthOutside');

%   legend(['A-SLGMRES-E(28,2,2); cycle= ', num2str(sol4(1,1)),'; t= ', num2str(sol4(1,2)),'s.'], ...
%   ['PD-GMRES(30); cycle= ', num2str(sol6(1,1)),'; t= ', num2str(sol6(1,2)),'s.'],'Location','SouthOutside');
% %

% legend(['LGMRES(28,2); last cycle= ', num2str(sol1(1,1)),'; t= ', num2str(sol1(1,2)),'sec.'], ...
% ['GMRES-E(28,2); last cycle= ', num2str(sol2(1,1)),'; t= ', num2str(sol2(1,2)),'sec.'], ...
% ['LGMRES-E(27,2,1); last cycle= ', num2str(sol4(1,1)),'; t= ', num2str(sol4(1,2)),'sec.'],'Location','SouthOutside');

% legend(['A-SLGMRES-E(28,2,2); last cycle= ', num2str(sol3(1,1)),'; t= ', num2str(sol3(1,2)),'sec.'], ...
% ['Switch-LGMRES-E(28,2,2); last cycle= ', num2str(sol5(1,1)),'; t= ', num2str(sol5(1,2)),'sec.'],'Location','SouthOutside');


%title('cavity10.mat')
%  hold on
%  figure(2)
% %subplot(2,1,2);
% title(Name_Matrix)
% xlabel('Number of restart cycles'); ylabel('m, restart parameter')
%  legend(['A-SLGMRES-E(28,2,2)'], ...
%  ['PD-GMRES(30)'],'Location','SouthOutside');

 semilogy(LGMRES_logres,color_lgmres) %lgmres
 hold on
  semilogy(logres_pd_gmres,color_pd_gmres) %pd_gmres

 semilogy(pd_full_Lgmres_logres,color_pd_lgmres) %pd_full_lgmres

 semilogy(PD_ALgmres_logres,color_pd_Algmres) %pd_algmres


title(Name_Matrix);
 xlabel('Number of Restart Cycle');ylabel('|rj|/|r0|');

% ##legend(['GMRES(30); cycle= ', num2str(sol1(1,1)),'; t= ', num2str(sol1(1,2)),' s.'], ...
% ##  ['LGMRES(28,2); cycle= ', num2str(sol2(1,1)),'; t= ', num2str(sol2(1,2)),' s.'], ...
% ##  ['GMRES-E(28,2); cycle= ', num2str(sol3(1,1)),'; t= ', num2str(sol3(1,2)),' s.'], ...
% ##  ['LGMRES-E(27,2,1); cycle= ', num2str(sol4(1,1)),'; t= ', num2str(sol4(1,2)),' s.'], ...
% legend( ['A-PD-LGMRES-E(28,2,2); cycle= ', num2str(sol5(1,1)),'; t= ', num2str(sol5(1,2)),' s.'], ...
 legend(['LGMRES(27,3); cycle= ', num2str(sol(1,1)),'; time= ', num2str(sol(1,2)),' s.'], ...
 ['PD-GMRES(30;2;0.8); cycle= ', num2str(sol1(1,1)),'; t= ', num2str(sol1(1,2)),' s.'], ...
   ['PD-fLGMRES(27;3;2;0.8); cycle= ', num2str(sol2(1,1)),'; t= ', num2str(sol2(1,2)),' s.'], ...
    ['PD-ALGMRES(27;3;2;0.8); cycle= ', num2str(sol3(1,1)),'; t= ', num2str(sol3(1,2)),' s.']);
 hold on
