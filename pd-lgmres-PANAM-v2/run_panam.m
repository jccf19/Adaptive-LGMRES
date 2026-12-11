function out = run_panam(repetitions, ratios)
% Run from repository root. Optional subset for a pilot run.
root=setup_paths(); cfg=default_config();
if nargin<1, repetitions=5; end
if nargin<2, ratios=10.^(-8:2:8); end
assert(repetitions>=1 && repetitions==fix(repetitions)); ratios=sort(unique(ratios(:)'));
out=tempname(fullfile(root,'results')); mkdir(out);
fprintf("Output directory: %s\n",out);
labels={'GMRES(30)','LGMRES(28,2)','PD-GMRES(30)','PD-LGMRES(28,2)'};
metadata=struct('version',version,'computer',computer,'date',datestr(now,31),'repetitions',repetitions);
metadata.environment=panam_environment();
metadata.protocol='v2: cyclic method order, untimed warmup';
metadata.preconditioning='none';
metadata.max_cycles=cfg.itermax-1;
% Warm up all solver paths on a small deterministic system.
test_panam();
for i=1:numel(ratios)
    D=load(fullfile(root,'data',sprintf('flow_benchmark_2d_case_1_Kf%.0e.mat',ratios(i))));
    A=D.A; b=D.b; props(i,:)=[D.K_fracture/D.K_matrix,size(A,1),nnz(A),condest(A),norm(A-A','fro')/norm(A,'fro')];
    for rep=1:repetitions
        for j=mod((0:3)+rep+i-2,4)+1
            fprintf('Ratio %g, repetition %d, %s\n',ratios(i),rep,labels{j});
            switch j
                case 1, [x,~,t,h,s]=gmres_m(A,b,30,cfg.itermax,cfg.tolerance);
                case 2, [x,~,t,h,s]=lgmres(A,b,28,2,cfg.itermax,cfg.tolerance);
                case 3, [x,~,t,h,s]=PD_GMRES_m_1(A,b,30,cfg.alpha,cfg.delta,cfg.itermax,cfg.tolerance);
                case 4, [x,~,t,h,s]=PD_LGMRES(A,b,28,2,cfg.alpha,cfg.delta,cfg.itermax,cfg.tolerance);
            end
            runs(i,j,rep)=struct('time',t,'history',h,'stats',s,'true_residual',norm(b-A*x)/norm(b));
        end
        save(fullfile(out,'checkpoint.mat'),'runs','props','ratios','labels','cfg','metadata','-v7');
    end
end
save(fullfile(out,'panam_results.mat'),'runs','props','ratios','labels','cfg','metadata','-v7');
export_panam(out); fprintf('Output: %s\n',out);
end
