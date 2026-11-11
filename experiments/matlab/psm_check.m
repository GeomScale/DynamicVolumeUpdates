function psm_check(casefile, outcsv, mode, L, seed)
%PSM_CHECK PolytopeSamplerMatlab CRHMC on the polytope {Ax <= b} of a case file; indicator c.x <= c0.
%   mode 'proper': run until DynamicStepSize warm-up has finished, then 500 steps, then freeze (as relvol crhmccheck)
%   mode 'repo'  : the MetabolicPolytopesCuttingPlanes protocol: ceil(15 dim^0.52) steps, then freeze
%   Records L steps of simdLen = 4 chains, then appends: case,mode,seed,d,dim,warmup_steps,mean,tau_bm,stepsize,
%   accept_rate,sec_per_step,exact_rho, plus the step size after 1,2,4,8x the repo burn-in (mode repo) to the CSV.
%   Bounds: lb = -1e7, ub = 1e7 (volesti's crhmc_input default), so the input matches relvol's box=0.
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(fullfile(root, 'src')); init();   % root = repository root
txt = splitlines(fileread(casefile)); txt = txt(~startsWith(txt, '#')); t = strsplit(strtrim(strjoin(txt, ' ')));
d = str2double(t{1}); m = str2double(t{2}); p = 2;
A = reshape(str2double(t(p+1:p+m*d)), d, m)'; p = p + m*d; b = str2double(t(p+1:p+m))'; p = p + m;
c = str2double(t(p+1:p+d))'; p = p + d; c0 = str2double(t{p+1}); lex = str2double(t{p+2});
pr = struct('Aeq', sparse(0, d), 'beq', zeros(0, 1), 'Aineq', sparse(A), 'bineq', b, 'lb', -1e7*ones(d, 1), 'ub', 1e7*ones(d, 1));
o = default_options(); o.presolve.runSimplify = true; o.presolve.logFunc = @(tag, msg) 0;
so = o; so.maxTime = 1e7; so.startTime = tic; so.maxStep = Inf; so.N = Inf; so.simdLen = 4; so.initalStepSize = 0.2;
so.freezeMCMCAfterSamples = Inf; so.module = setdiff(so.module, {'ProgressBar'}, 'stable'); so.logging = []; so.seed = uint32(seed);
P = Polytope(pr, o); s = Sampler(P, so); dim = size(s.x, 2); nb = ceil(15 * dim^0.52);
dss = [];
for j = 1:numel(s.module), if isa(s.module{j}, 'DynamicStepSize'), dss = s.module{j}; end, end
k = 0; trace = nan(1, 4);
if strcmp(mode, 'proper')
    while ~dss.warmupFinished && k < 200000, s.step(); k = k + 1; end
    wu = k;
    for j = 1:500, s.step(); end
    s.freezed = true;
else
    for j = 1:nb, s.step(); end
    wu = -1; s.freezed = true;
end
ind = zeros(L, 4); acc = 0; t0 = tic;
for j = 1:L
    s.step(); acc = acc + mean(s.accept);
    X = (s.problem.T * s.x' + s.problem.y);   % d x simdLen, original coordinates
    ind(j, :) = (c' * X <= c0);
    if strcmp(mode, 'repo')
        for q = 1:4, if j == nb * 2^(q-1), trace(q) = s.stepSize; end, end
    end
end
sps = toc(t0) / L;
r = mean(ind(:));
% batch-means tau per chain (same formula as relvol ess_batch_means), pooled ESS
ess = 0;
for q = 1:4
    h = ind(:, q); b2 = floor(sqrt(L)); a = floor(L / b2);
    bm = mean(reshape(h(1:a*b2), b2, a), 1);
    tau = max(b2 * var(bm) / max(r * (1 - r), eps), 1);
    ess = ess + a * b2 / tau;
end
fid = fopen(outcsv, 'a');
fprintf(fid, '%s,%s,%d,%d,%d,%d,%.6g,%.6g,%.6g,%.4g,%.4g,%.6g,%.4g,%.4g,%.4g,%.4g\n', casefile, mode, seed, d, dim, wu, ...
        r, 4 * L / ess, s.stepSize, acc / L, sps, exp(lex), trace);
fclose(fid);
end
