function baseline = original_calls(data_file)
% Derived from original master: same computation and same mislabeled outputs.
%%modificado por jccf 10 de octubre de 2026



sol1=zeros(1,2); %GMRES(m)
sol2=zeros(1,2); %LGMRES(m,l)
##sol3=zeros(1,2); %GMRES-E(m,d)
##sol4=zeros(1,2); %LGMRES-E(m,d,l)
##sol5=zeros(1,2); %A-PD-LGMRES-E(m,d,l)
##sol6=zeros(1,2); %SLGMRES-E-s(m,d,l)
sol7=zeros(1,2); %PD-GMRES(m)
sol8=zeros(1,2); %PD-ALGMRES


%load flow_benchmark_2d_case_1_Kf1e+08.mat;
%load(data_file);
%load flow_benchmark_2d_case_1_Kf1e+02.mat;
%load flow_benchmark_2d_case_1_Kf1e-06.mat;
load flow_benchmark_2d_case_1_Kf1e+08.mat;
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

##%%   GMRES-E(m,d)
##          color_gmrese='k';
##          mE=28;
##          dE=2;
##          [xsol_3, time_gmrese,  lastcycle_gmrese, logres_gmrese]=GMRES_E(A,b,mE,dE,itermax, tolerance);
##          sol3(:,1)= time_gmrese;
##          sol3(:,2)= lastcycle_gmrese
##
##%% LGMRES-E(m,d,l)
##           color_lgmrese='c';
##           mLE=27;
##           dLE=2;
##           lLE=1;
##           [xsol4, time_lgmrese, lastcycle_lgmrese, logres_lgmrese]=LGMRES_E_v2(A,b,mLE, lLE, dLE,itermax, tolerance);
##           sol4(:,1)= time_lgmrese;
##           sol4(:,2)= lastcycle_lgmrese
##
##%% A-PD-LGMRES-E(m,d,l)
##        color_pd_lgmrese='m+';
##        mApd=28;
##        dApd=2;
##        lApd=2;
##        epsilon=0.01;
##        [xsol5, time_A_pd_lgmrese, lastcycle_A_pd_lgmrese, logres_A_pd_lgmrese]=Adaptive_PD_lgmres_e(A,b,itermax,alpha,delta,mApd,dApd,lApd, epsilon, tolerance);
##        sol5(:,1)= time_A_pd_lgmrese;
##        sol5(:,2)= lastcycle_A_pd_lgmrese
##
##% %% SLGMRES-E-s(m,d,l)
##         color_slgmrese='m.-:';
##          mLE=28;
##          dLE=2;
##          lLE=2;
##         epsilon=0.01;
##         [xsol6, time_slgmrese, lastcycle_slgmrese, logres_slgmrese]=Adaptive_lgmres_e_switch(A,b,mLE, lLE, dLE,itermax,epsilon, tolerance);
##         sol6(:,1)= time_slgmrese;
##        sol6(:,2)= lastcycle_slgmrese
##
##%%       %PD-GMRES(m)
##         color_pd_gmres='m*';
##         mPD=30;
##         [xsol7, time_pd_gmres, lastcycle_pd_gmres, logres_pd_gmres]=PD_GMRES_m_1(A,b, mPD, alpha, delta,itermax, tolerance);
##         sol7(:,1)= time_pd_gmres;
##        sol7(:,2)= lastcycle_pd_gmres
##
##%% PD-ALgmres(mj, lj) -- PROPUESTA
       color_pd_lgmres_adap='g';
        mPd=28; lL=2;
        [xsol8, time_pd_algmres, lastcycle_pd_algmres, logres_pd_algmres]= PD_ALGMRES(A,b,mPd, lL, alpha, delta,itermax, tolerance);
        sol8(:,1)= time_pd_algmres;
        sol8(:,2)= lastcycle_pd_algmres

##%% PD-ALgmres(mj, lj) -- PROPUESTA CNMAC 2026
        color_pd_lgmres='g+';
        mPd=28; lL=2;
        [xsol9, time_pd_lgmres, lastcycle_pd_lgmres, logres_pd_lgmres]= PD_LGMRES(A,b,mPd, lL, alpha, delta,itermax, tolerance);
        sol9(:,1)= time_pd_lgmres;
        sol9(:,2)= lastcycle_pd_lgmres

 end


baseline = struct([]);
baseline(1).x = xsol_1;
baseline(1).lastcycle = time_gmres; % original master receives output 2 here
baseline(1).logres = logres_gmres;
baseline(2).x = xsol_2;
baseline(2).lastcycle = time_lgmres; % original master receives output 2 here
baseline(2).logres = logres_lgmres;
##baseline(3).x = xsol_3;
##baseline(3).lastcycle = time_gmrese; % original master receives output 2 here
##baseline(3).logres = logres_gmrese;
##baseline(4).x = xsol4;
##baseline(4).lastcycle = time_lgmrese; % original master receives output 2 here
##baseline(4).logres = logres_lgmrese;
##baseline(5).x = xsol5;
##baseline(5).lastcycle = time_A_pd_lgmrese; % original master receives output 2 here
##baseline(5).logres = logres_A_pd_lgmrese;
##baseline(6).x = xsol6;
##baseline(6).lastcycle = time_slgmrese; % original master receives output 2 here
##baseline(6).logres = logres_slgmrese;
#baseline(7).x = xsol7;
#baseline(7).lastcycle = time_pd_gmres; % original master receives output 2 here
#baseline(7).logres = logres_pd_gmres;
baseline(8).x = xsol8;
baseline(8).lastcycle = time_pd_algmres; % original master receives output 2 here
baseline(8).logres = logres_pd_algmres;
baseline(9).x = xsol9;
baseline(9).lastcycle = time_pd_lgmres; % original master receives output 2 here
baseline(9).logres = logres_pd_lgmres;
end
