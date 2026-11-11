function psm_ecoli(outcsv, weight, L, seed)
%PSM_ECOLI B27 check with PolytopeSamplerMatlab: e_coli_core (sparse form, original bounds), event v_SUCDi <= 10
%   (reaction index 37 in MATLAB 1-based = 36 0-based; FVA range [0, 1000]). Reference 2.86e-3 (billiard, RDHR,
%   CDHR). weight = 1 default modules, 0 without DynamicWeight. Proper protocol: run until the step-size warm-up has
%   finished, 500 more steps, freeze; then L steps of 4 chains. Appends: weight,seed,r,tau_bm,stepsize,accept.
here = fileparts(mfilename('fullpath')); root = fileparts(fileparts(here));
addpath(fullfile(root, 'src')); init();   % root = repository root
tok = str2double(strsplit(strtrim(fileread(fullfile(root, 'data', 'e_coli_core.sf')))));
m = tok(1); n = tok(2); nnz = tok(3); T = reshape(tok(4:3+3*nnz), 3, nnz)';
S = sparse(T(:, 1), T(:, 2), T(:, 3), m, n); B = reshape(tok(4+3*nnz:3+3*nnz+2*n), 2, n)';
pr = struct('Aeq', S, 'beq', zeros(m, 1), 'lb', B(:, 1), 'ub', B(:, 2));
o = default_options(); o.presolve.runSimplify = true; o.presolve.logFunc = @(tag, msg) 0;
so = o; so.maxTime = 1e7; so.startTime = tic; so.maxStep = Inf; so.N = Inf; so.simdLen = 4; so.initalStepSize = 0.2;
so.freezeMCMCAfterSamples = Inf; so.module = setdiff(so.module, {'ProgressBar'}, 'stable'); so.logging = []; so.seed = uint32(seed);
if ~weight, so.module = setdiff(so.module, {'DynamicWeight'}, 'stable'); end
P = Polytope(pr, o); s = Sampler(P, so);
dss = []; for j = 1:numel(s.module), if isa(s.module{j}, 'DynamicStepSize'), dss = s.module{j}; end, end
k = 0; while ~dss.warmupFinished && k < 200000, s.step(); k = k + 1; end
for j = 1:500, s.step(); end
s.freezed = true;
r_idx = 37; c0 = 10;
ind = zeros(L, 4); acc = 0;
for j = 1:L
    s.step(); acc = acc + mean(s.accept);
    X = (s.problem.T * s.x' + s.problem.y);
    ind(j, :) = (X(r_idx, :) <= c0);
end
r = mean(ind(:)); ess = 0;
for q = 1:4
    h = ind(:, q); b2 = floor(sqrt(L)); a = floor(L / b2);
    bm = mean(reshape(h(1:a*b2), b2, a), 1);
    ess = ess + a * b2 / max(b2 * var(bm) / max(r * (1 - r), eps), 1);
end
fid = fopen(outcsv, 'a');
fprintf(fid, '%d,%d,%.6g,%.4g,%.4g,%.4g\n', weight, seed, r, 4 * L / ess, s.stepSize, acc / L);
fclose(fid);
end
