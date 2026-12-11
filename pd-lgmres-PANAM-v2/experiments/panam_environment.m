function e=panam_environment()
e=struct('version',version,'computer',computer);
vars={'OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'};
for k=1:numel(vars), e.(vars{k})=getenv(vars{k}); end
if isunix
 [~,e.os]=system('uname -a');
 [~,e.cpu]=system('lscpu 2>/dev/null');
 [~,e.memory]=system('free -b 2>/dev/null');
else
 e.os=getenv('OS'); e.cpu=getenv('PROCESSOR_IDENTIFIER'); e.memory='Record manually';
end
end
