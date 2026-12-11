function export_panam(out)
D=load(fullfile(out,'panam_results.mat')); r=D.ratios; L=D.labels; N=numel(r); R=D.metadata.repetitions;
colors=[0 .35 .65; .7 .35 0; .4 .2 .6; 0 .5 .4; .2 .2 .2]; styles={'-','--','-.',':','-'};
C=nan(N,4); T=C; S=C; status=cell(N,4);
f=fopen(fullfile(out,'table1_properties.csv'),'w'); fprintf(f,'ratio,n,nnz,condest_1,nonsymmetry_F\n'); fprintf(f,'%.16g,%d,%d,%.16g,%.16g\n',D.props'); fclose(f);
f=fopen(fullfile(out,'raw_runs.csv'),'w'); fprintf(f,'ratio,method,rep,cycles,seconds,status,true_residual\n');
for i=1:N
 for j=1:4
  a=squeeze(D.runs(i,j,:)); ok=arrayfun(@(z) z.stats.converged && z.true_residual<=D.cfg.tolerance,a); c=arrayfun(@(z) z.stats.cycles,a); t=[a.time];
  for k=1:R, fprintf(f,'%.16g,"%s",%d,%d,%.16g,%s,%.16g\n',r(i),L{j},k,c(k),t(k),a(k).stats.status,a(k).true_residual); end
  if all(ok) && all(c==c(1)), C(i,j)=c(1); T(i,j)=mean(t); S(i,j)=std(t); status{i,j}='OK';
  elseif all(ok), status{i,j}='VAR'; elseif any(ok), status{i,j}='MIX'; elseif all(arrayfun(@(z) strcmp(z.stats.status,'NC'),a)), status{i,j}='NC'; else, status{i,j}='FAIL'; end
 end
end
fclose(f);
for kind=2:3
 f=fopen(fullfile(out,sprintf('table%d.csv',kind)),'w'); fprintf(f,'ratio'); for j=1:4, fprintf(f,',"%s"',L{j}); end; fprintf(f,'\n');
 for i=1:N
  fprintf(f,'%.16g',r(i)); for j=1:4
   if isnan(C(i,j)), fprintf(f,',%s',status{i,j}); elseif kind==2, fprintf(f,',%d',C(i,j)); else, fprintf(f,',"%.6g +/- %.6g"',T(i,j),S(i,j)); end
  end; fprintf(f,'\n');
 end; fclose(f);
end
% Numeric exports and LaTeX tables (no fabricated values for NC).
for kind=1:3
 f=fopen(fullfile(out,sprintf('table%d.tex',kind)),'w'); fprintf(f,'\\begin{tabular}{lrrrr}\n\\hline\n');
 if kind==1, fprintf(f,'Ratio & $n$ & nnz & $\\widehat{\\kappa}_1$ & $\\eta_F$ \\\\ \n'); else, fprintf(f,'Ratio & GMRES & LGMRES & PD-GMRES & PD-LGMRES \\\\ \n'); end
 fprintf(f,'\\hline\n');
 for i=1:N
  fprintf(f,'$10^{%g}$',log10(r(i)));
  if kind==1, fprintf(f,' & %d & %d & %.4g & %.4g',D.props(i,2:5)); else
   for j=1:4
    if isnan(C(i,j)), fprintf(f,' & %s',status{i,j}); elseif kind==2, fprintf(f,' & %d',C(i,j)); else, fprintf(f,' & $%.3g \\pm %.2g$',T(i,j),S(i,j)); end
   end
  end; fprintf(f,' \\\\ \n');
 end; fprintf(f,'\\hline\n\\end{tabular}\n'); fclose(f);
end
fig=figure('visible','off'); loglog(r,D.props(:,4),'o-'); grid on; xlabel('Permeability ratio'); ylabel('Estimated 1-norm condition number'); emit(fig,out,'figure1_condition');
for i=1:N
 fig=figure('visible','off');
 for panel=1:2
 subplot(1,2,panel); hold on;
 for j=1:4, h=D.runs(i,j,1).history; semilogy(0:numel(h)-1,max(h,realmin),styles{j},'Color',colors(j,:),'LineWidth',1.5); end
 xmax=max(arrayfun(@(z) z.stats.cycles,D.runs(i,:,1)));
 if panel==2, good=C(i,isfinite(C(i,:))); if ~isempty(good), xmax=min(xmax,max(1,ceil(1.1*max(good)))); end; end
 plot([0,max(1,xmax)],[D.cfg.tolerance,D.cfg.tolerance],'k:','HandleVisibility','off'); xlim([0,max(1,xmax)]);
 set(gca,'YScale','log'); grid on; xlabel('Restart cycles'); ylabel('Relative residual norm'); legend(L,'location','northeast'); title(sprintf('Ratio = %g, panel %d',r(i),panel));
 end
 set(fig,'position',[100 100 1100 450]); emit(fig,out,sprintf('figure2_convergence_%02d',i));
 fig=figure('visible','off'); hold on;
 for j=3:4, h=D.runs(i,j,1).stats.restart_history; stairs(1:numel(h),h,styles{j},'Color',colors(j,:),'LineWidth',1.5); end
 grid on; xlabel('Restart cycle'); ylabel('Restart parameter'); legend(L(3:4),'location','northeast'); title(sprintf('Ratio = %g',r(i))); emit(fig,out,sprintf('figure5_restart_%02d',i));
end
for kind=3:4
 if kind==3, M=C; yl='Log_{10} cycle ratio'; else, M=T; yl='Log_{10} time ratio'; end
 fig=figure('visible','off'); hold on; Y=[log10(bsxfun(@rdivide,M(:,1),M(:,2:4))),log10(M(:,2)./M(:,4)),log10(M(:,3)./M(:,4))];
 for j=1:5, plot(log10(r),Y(:,j),[styles{j},'o'],'Color',colors(j,:),'LineWidth',1.4); end; plot(log10(r),zeros(size(r)),'k:','HandleVisibility','off'); grid on; xlabel('Log_{10} permeability ratio'); ylabel(yl); legend({'GMRES/LGMRES','GMRES/PD-GMRES','GMRES/PD-LGMRES','LGMRES/PD-LGMRES','PD-GMRES/PD-LGMRES'},'location','northeast'); emit(fig,out,sprintf('figure%d_relative',kind));
end
% Status map: no ratios are invented for unsuccessful runs.
fig=figure('visible','off'); hold on;
for i=1:N
 for j=1:4
  text(log10(r(i)),j,status{i,j},'HorizontalAlignment','center');
 end
end
set(gca,'YTick',1:4,'YTickLabel',L,'XTick',log10(r)); xlim([min(log10(r))-1,max(log10(r))+1]); ylim([.5,4.5]); grid on; xlabel('Log_{10} permeability ratio'); title('Convergence status across repetitions'); emit(fig,out,'figure6_status');
end
function emit(fig,out,name)
set(fig,'paperpositionmode','auto'); print(fig,fullfile(out,[name,'.pdf']),'-dpdf'); print(fig,fullfile(out,[name,'.png']),'-dpng','-r200'); close(fig);
end
