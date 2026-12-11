%%modificado por jccf 10 de octubre de 2026
clear all
clc

sol1=zeros(1,2); %GMRES(m)
sol2=zeros(1,2); %LGMRES(m,l)
sol3=zeros(1,2); %GMRES-E(m,d)
sol4=zeros(1,2); %LGMRES-E(m,d,l)
sol5=zeros(1,2); %A-PD-LGMRES-E(m,d,l)
sol6=zeros(1,2); %SLGMRES-E-s(m,d,l)
sol7=zeros(1,2); %PD-GMRES(m)
sol8=zeros(1,2); %PD-ALGMRES


%load flow_benchmark_2d_case_1_Kf1e+08.mat;
load flow_benchmark_2d_case_1_Kf1e+06.mat;
%load flow_benchmark_2d_case_1_Kf1e+02.mat;
%load flow_benchmark_2d_case_1_Kf1e-06.mat;
%load flow_benchmark_2d_case_1_Kf1e+08.mat;
%%%%%%%%%%%%%%%%%%%%%%%%%%%
%A=Problem.A;
%b=Problem.b;
%b=b(:,1);
[ss,n]=size (A);
%%  Parametros
       alpha=2; %
       delta=0.8; %
       opts_tol=1e-9;
       itermax=1000;
       tolerance=1e-9;

%% Precondicionadores
%     [L,U] = ilu(A);
%      [L,U] = ilu(A,struct('type','ilutp','droptol',1e-6));
%     M=L*U;
%     A=M\A; b=M\b;

%Name_Matrix= 'Add20';
p=1;
for c=1:1
%% (1) GMRES(m)
         color_gmres='b';
         m=30;
         [xsol_1, time_gmres, lastcycle_gmres, logres_gmres]=gmres_m(A,b,m,itermax,tolerance);
         sol1(:,1)= time_gmres;
         sol1(:,2)= lastcycle_gmres

%% LGMRES(m,l)
          color_lgmres='r';
          mL=28;
          lL=2;
          [xsol_2, time_lgmres,  lastcycle_lgmres, logres_lgmres]=lgmres(A,b,mL,lL,itermax,tolerance);
          sol2(:,1)= time_lgmres;
          sol2(:,2)= lastcycle_lgmres

%%   GMRES-E(m,d)
          color_gmrese='k';
          mE=28;
          dE=2;
          [xsol_3, time_gmrese,  lastcycle_gmrese, logres_gmrese]=GMRES_E(A,b,mE,dE,itermax, tolerance);
          sol3(:,1)= time_gmrese;
          sol3(:,2)= lastcycle_gmrese

%% LGMRES-E(m,d,l)
           color_lgmrese='c';
           mLE=27;
           dLE=2;
           lLE=1;
           [xsol4, time_lgmrese, lastcycle_lgmrese, logres_lgmrese]=LGMRES_E_v2(A,b,mLE, lLE, dLE,itermax, tolerance);
           sol4(:,1)= time_lgmrese;
           sol4(:,2)= lastcycle_lgmrese

%% A-PD-LGMRES-E(m,d,l)
        color_pd_lgmrese='m+';
        mApd=28;
        dApd=2;
        lApd=2;
        epsilon=0.01;
        [xsol5, time_A_pd_lgmrese, lastcycle_A_pd_lgmrese, logres_A_pd_lgmrese]=Adaptive_PD_lgmres_e(A,b,itermax,alpha,delta,mApd,dApd,lApd, epsilon, tolerance);
        sol5(:,1)= time_A_pd_lgmrese;
        sol5(:,2)= lastcycle_A_pd_lgmrese

% %% SLGMRES-E-s(m,d,l)
         color_slgmrese='m.-:';
          mLE=28;
          dLE=2;
          lLE=2;
         epsilon=0.01;
         [xsol6, time_slgmrese, lastcycle_slgmrese, logres_slgmrese]=Adaptive_lgmres_e_switch(A,b,mLE, lLE, dLE,itermax,epsilon, tolerance);
         sol6(:,1)= time_slgmrese;
        sol6(:,2)= lastcycle_slgmrese

%%       %PD-GMRES(m)
         color_pd_gmres='m*';
         mPD=30;
         [xsol7, time_pd_gmres, lastcycle_pd_gmres, logres_pd_gmres]=PD_GMRES_m_1(A,b, mPD, alpha, delta,itermax, tolerance);
         sol7(:,1)= time_pd_gmres;
        sol7(:,2)= lastcycle_pd_gmres

%% PD-ALgmres(mj, lj) -- PROPUESTA
        color_pd_lgmres_adap='g';
        mPd=28; lL=2;
        [xsol8, time_pd_algmres, lastcycle_pd_algmres, logres_pd_algmres]= PD_ALGMRES(A,b,mPd, lL, alpha, delta,itermax, tolerance);
        sol8(:,1)= time_pd_algmres;
        sol8(:,2)= lastcycle_pd_algmres

%% PD-ALgmres(mj, lj) -- PROPUESTA CNMAC 2026
        color_pd_lgmres='g+';
        mPd=28; lL=2;
        [xsol9, time_pd_lgmres, lastcycle_pd_lgmres, logres_pd_lgmres]= PD_LGMRES(A,b,mPd, lL, alpha, delta,itermax, tolerance);
        sol9(:,1)= time_pd_lgmres;
        sol9(:,2)= lastcycle_pd_lgmres

 end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Gráficos
% (1)
 semilogy(logres_gmres, color_gmres)
 hold on
% (2)
 semilogy(logres_lgmres, color_lgmres)
% (3)
  semilogy(logres_gmrese, color_gmrese)
% (4)
  semilogy(logres_lgmrese, color_lgmrese)
% (5)
  semilogy(logres_A_pd_lgmrese, color_pd_lgmrese)
% (6)
  semilogy(logres_slgmrese, color_slgmrese)
% (7)
 semilogy(logres_pd_gmres, color_pd_gmres)
% (8)
 semilogy(logres_pd_algmres,  color_pd_lgmres_adap)
 % (9)
 semilogy(logres_pd_lgmres,  color_pd_lgmres)

title('flow benchmark 2d case 1 Kf1e+06','FontSize',16)
xlabel('Number of Restart Cycle');ylabel('|rj|/|r0|');
legend(['GMRES(30); t= ', num2str(sol1(1,1)),' s; cycles = ', num2str(sol1(1,2))], ...
  ['LGMRES(28,2);   t= ', num2str(sol2(1,1)),' s; cycles = ', num2str(sol2(1,2))], ...
  ['GMRES-E(28,2);   t= ', num2str(sol3(1,1)),' s; cycles = ', num2str(sol3(1,2))], ...
  ['LGMRES-E(28,2,1);   t= ', num2str(sol4(1,1)),' s; cycles = ', num2str(sol4(1,2))], ...
  ['PD-LGMRES-E(28,2,1);   t= ', num2str(sol5(1,1)),' s; cycles = ', num2str(sol5(1,2))], ...
  ['SLGMRES-E(28,2,1);   t= ', num2str(sol6(1,1)),' s; cycles = ', num2str(sol6(1,2))], ...
  ['PD-GMRES(28,2, 0.8);   t= ', num2str(sol7(1,1)),' s; cycles = ', num2str(sol7(1,2))], ...
 ['PD-ALGMRES(2 8,2,0.8);    t= ', num2str(sol8(1,1)),' s; cycles = ', num2str(sol8(1,2))], ...
  ['PD-LGMRES(2 8,2,0.8);    t= ', num2str(sol9(1,1)),' s; cycles = ', num2str(sol9(1,2))], 'Location',  'northeast');

 hold on
