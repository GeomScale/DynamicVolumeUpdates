function run_repo_jobs(jobfile, outcsv, repo_root)
%RUN_REPO_JOBS Run the note's relative_volume() (src/ of this repository) on benchmark case files.
%   Each line of jobfile: <case path> <eps> <rep> [key=value ...]   (key=value override default_params fields)
%   Appends one CSV line per job to outcsv, in the format of build/relvol:
%   case,method,params,seed,d,m,log_rho,levels,time,steps,refl,extra,failures,log_rho_exact
%   extra = number of ratios whose sliding window did not converge.
%   The repo code is called unchanged; the polytope {Ax <= b} is passed as Aineq/bineq with an LP bounding box.
jobs = strtrim(splitlines(fileread(jobfile)));
jobs = jobs(~cellfun(@isempty, jobs));
lpo = optimoptions('linprog', 'Display', 'none', 'Algorithm', 'interior-point');   % HiGHS dual simplex fails in this R2025b install
% bounding boxes (computed before init(), to keep the sampler path out of the LPs)
boxes = containers.Map();
for k = 1:numel(jobs)
    tok = strsplit(jobs{k});
    if isKey(boxes, tok{1}), continue; end
    [~, nm] = fileparts(tok{1});
    cachef = fullfile(fileparts(outcsv), 'e12_boxes', [nm '.mat']);
    if exist(cachef, 'file'), q = load(cachef); boxes(tok{1}) = q.bx; continue; end
    [d, ~, A, b] = read_case(tok{1});
    lb = zeros(d, 1); ub = zeros(d, 1);
    for j = 1:d
        e = zeros(d, 1); e(j) = 1;
        lb(j) = lpval(e, A, b, lpo);
        ub(j) = -lpval(-e, A, b, lpo);
    end
    boxes(tok{1}) = [lb ub];
    if ~exist(fileparts(cachef), 'dir'), mkdir(fileparts(cachef)); end
    bx = [lb ub]; save(cachef, 'bx');
end
addpath(fullfile(repo_root, 'src'));
init();
for k = 1:numel(jobs)
    tok = strsplit(jobs{k});
    casefile = tok{1}; eps = str2double(tok{2}); rep = str2double(tok{3});
    opts = struct('epsilon', eps, 'verb', 0);
    for q = 4:numel(tok)
        kv = strsplit(tok{q}, '=');
        opts.(kv{1}) = str2double(kv{2});
    end
    [d, m, A, b, c, c0, lex] = read_case(casefile);
    bx = boxes(casefile); lb = bx(:, 1); ub = bx(:, 2);   % redundant bounding box
    w = ub - lb;
    problem = struct('Aeq', sparse(0, d), 'beq', zeros(0, 1), 'Aineq', sparse(A), 'bineq', b, ...
                     'lb', lb - 1e-6 * w, 'ub', ub + 1e-6 * w);
    status = 0; lr = NaN; nph = 0; steps = 0; nconv = 0;
    t0 = tic;
    try
        evalc('[rho, res] = relative_volume(problem, c, c0, opts);');
        lr = res.log_rho; nph = res.n_phases; steps = res.total_steps; nconv = sum(~res.converged);
    catch ME
        status = 1;
        fprintf(2, 'job %s failed: %s\n', jobs{k}, ME.message);
        for s = ME.stack', fprintf(2, '  at %s:%d\n', s.file, s.line); end
    end
    el = toc(t0);
    [~, nm, ext] = fileparts(casefile);
    ps = sprintf('eps=%g', eps);
    for q = 4:numel(tok), ps = [ps ';' tok{q}]; end %#ok<AGROW>
    fid = fopen(outcsv, 'a');
    fprintf(fid, '%s%s,repo_matlab,%s,%d,%d,%d,%.10g,%d,%.6g,%d,0,%d,%d,%.10g\n', nm, ext, ps, rep, d, m, ...
            lr, nph, el, steps, nconv, status, lex);
    fclose(fid);
end
end

function v = lpval(f, A, b, lpo)
% min f'x over Ax <= b; interior-point, then interior-point-legacy (HiGHS fails in this install)
[~, v, flag] = linprog(f, A, b, [], [], [], [], lpo);
if isempty(v) || flag <= 0
    o2 = optimoptions(lpo, 'Algorithm', 'interior-point-legacy');
    [~, v, flag] = linprog(f, A, b, [], [], [], [], o2);
end
if isempty(v) || flag <= 0, error('bounding-box LP failed (exitflag %d)', flag); end
end

function [d, m, A, b, c, c0, lex] = read_case(f)
txt = splitlines(fileread(f));
txt = txt(~startsWith(txt, '#'));
tok = strsplit(strtrim(strjoin(txt, ' ')));
d = str2double(tok{1}); m = str2double(tok{2}); p = 2;
v = str2double(tok(p+1:p+m*d)); p = p + m*d;
A = reshape(v, d, m)';
b = str2double(tok(p+1:p+m))'; p = p + m;
c = str2double(tok(p+1:p+d))'; p = p + d;
c0 = str2double(tok{p+1}); lex = str2double(tok{p+2});
end
