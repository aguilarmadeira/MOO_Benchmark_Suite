function PB = kursawe_k_3D()
%KURSAWE_K_3D  MOO Benchmark Suite v2: Kursawe, n = 3, 2 objectives, pattern K, baseline.
%
% Copyright (C) 2026 J. F. A. Madeira
%
% Objectives F(z) = f(T(z)): f is the original problem (embedded below), T a coordinate-wise increasing
% piecewise-affine bijection of the canonical interval. Continuous coordinates: values in the original box;
% ordered discrete: grid index 1..m (uniform grid); categorical: labels k<i>_1..k<i>_m. The reference Pareto
% front of this instance and its status are in catalogue.csv, not here.
% Variables: x1:K x2:K x3:K
% Usage: PB = kursawe_k_3D(); F = PB.func_idx(PB.x0_idx);   % column vector of 2 objectives
%
lb = [-5.0 -5.0 -5.0];
ub = [5.0 5.0 5.0];
tk = [0.4 0.5; 0.15 0.5; 0.225 0.5];   % knots of T (rows: coordinates; working value for continuous, canonical u for finite)
tv = [0.0 0.62704; 0.0 0.76704; 0.0 0.9070400000000001];   % their images
m = 41;
vt = {'K','K','K'};
E = cell(1, 3);
E{1} = [10.0 25.0 11.0 32.0 17.0 22.0 38.0 8.0 37.0 4.0 40.0 31.0 26.0 29.0 6.0 21.0 13.0 27.0 1.0 34.0 33.0 14.0 19.0 2.0 39.0 35.0 18.0 41.0 3.0 9.0 16.0 23.0 30.0 5.0 12.0 20.0 28.0 36.0 7.0 15.0 24.0];   % label j -> grid node
E{2} = [16.0 11.0 27.0 24.0 32.0 22.0 15.0 40.0 30.0 33.0 39.0 12.0 38.0 36.0 7.0 20.0 35.0 2.0 5.0 29.0 14.0 41.0 3.0 8.0 34.0 19.0 25.0 4.0 10.0 17.0 23.0 31.0 6.0 13.0 21.0 28.0 37.0 1.0 9.0 18.0 26.0];   % label j -> grid node
E{3} = [5.0 28.0 35.0 37.0 9.0 18.0 12.0 29.0 13.0 16.0 21.0 1.0 22.0 7.0 26.0 30.0 32.0 40.0 10.0 34.0 20.0 4.0 33.0 14.0 39.0 25.0 6.0 38.0 17.0 24.0 41.0 2.0 8.0 15.0 23.0 31.0 3.0 11.0 19.0 27.0 36.0];   % label j -> grid node
ProblemData = cell(1, 3);
ProblemData{1} = arrayfun(@(j) sprintf('k1_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{2} = arrayfun(@(j) sprintf('k2_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{3} = arrayfun(@(j) sprintf('k3_%d', j), (1:m)', 'UniformOutput', false);
PB.name = 'kursawe_k_3D';
PB.base_problem = 'Kursawe';
PB.suite = 'MOO Benchmark Suite v2';
PB.nvar = 3;
PB.nobj = 2;
PB.var_types = vt;
PB.pattern = 'K';
PB.strategy = 'baseline';
PB.cardinality = [41 41 41];
PB.lb = lb(:); PB.ub = ub(:);
PB.m = m;
PB.ProblemData = ProblemData;
PB.x0_idx = [31.0 31.0 26.0];   % protocol starting point (Halton)
D = struct('name', 'kursawe_k_3D', 'n', 3, 'm', m, 'lb', lb(:), 'ub', ub(:));
D.tk = tk; D.tv = tv; D.vt = vt; D.E = E;
PB.func_idx = @(z) objective(z, D);
PB.decode = @(z) decode(z, D);
PB.idx2cell = @(z) idx2cell(z, D);
PB.cell2idx = @(xr) cell2idx(xr, D);
PB.func_F = @(xr) objective(cell2idx(xr, D), D);
end

function f = objective(z, D)
f = Kursawe_orig(decode(z, D));
f = f(:);
end

function x = decode(z, D)
if ~isnumeric(z) || numel(z) ~= D.n || ~all(isfinite(z(:)))
    error('%s: z must be a finite numeric vector with %d entries.', D.name, D.n);
end
x = zeros(D.n, 1);
for i = 1:D.n
    a = D.lb(i); b = D.ub(i);
    switch D.vt{i}
        case 'C'
            v = z(i); tl = 1e-12 * (b - a);
            if v < a - tl || v > b + tl, error('%s: x%d = %g outside [%g, %g].', D.name, i, v, a, b); end
            x(i) = T_map(min(max(v, a), b), [a, D.tk(i, :), b], [a, D.tv(i, :), b]); continue
        case 'D'
            k = z(i); if k ~= round(k) || k < 1 || k > D.m, error('%s: x%d must be an integer in 1..%d.', D.name, i, D.m); end
            u = (k - 1) / (D.m - 1);
        otherwise
            k = z(i); if k ~= round(k) || k < 1 || k > D.m, error('%s: x%d must be a label index in 1..%d.', D.name, i, D.m); end
            u = (D.E{i}(k) - 1) / (D.m - 1);
    end
    x(i) = T_map(u, [0, D.tk(i, :), 1], [a, D.tv(i, :), b]);
end
end

function x = T_map(u, us, xs)
% increasing piecewise-affine bijection through the points (us(j), xs(j)); exact at the knots by equality only
j = find(u == us, 1);
if ~isempty(j), x = xs(j); return; end
j = find(us > u, 1); j = min(max(j, 2), numel(us));
x = xs(j-1) + (u - us(j-1)) * (xs(j) - xs(j-1)) / (us(j) - us(j-1));
end

function xr = idx2cell(z, D)
xr = cell(1, D.n);
for i = 1:D.n
    if strcmp(D.vt{i}, 'K'), xr{i} = sprintf('k%d_%d', i, z(i)); else, xr{i} = z(i); end
end
end

function z = cell2idx(xr, D)
if ~iscell(xr) || numel(xr) ~= D.n, error('%s: x must be a cell with %d entries.', D.name, D.n); end
z = zeros(1, D.n);
for i = 1:D.n
    if strcmp(D.vt{i}, 'K')
        s = xr{i}; p = sprintf('k%d_', i);
        if ~ischar(s) || numel(s) <= numel(p) || ~strcmp(s(1:numel(p)), p), error('%s: x%d must be a label k%d_j.', D.name, i, i); end
        z(i) = str2double(s(numel(p)+1:end));
    else
        v = xr{i}; if ~isnumeric(v) || ~isscalar(v) || ~isfinite(v), error('%s: x%d must be a finite number.', D.name, i); end
        z(i) = v;
    end
end
end

% ---- original problem (MOModels_Matlab, DMS collection) ----
function f = Kursawe_orig(x)
%###############################################################################
%
%   As described by F. Kursawe in "A variant of evolution strategies for
%   vector optimization", in H. P. Schwefel and R. Männer, editors, Parallel 
%   Problem Solving from Nature, 1st Workshop, PPSN I, volume 496 of Lecture 
%   Notes in Computer Science, pages 193-197, Berlin, Germany, Oct 1991, 
%   Springer-Verlag.
%
%   In the above paper the variables bounds were not set.
%   We considered -5.0 <= x[i] <= 5.0, i=1,2,3.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2010.
%
%   Written by the authors in June 1, 2010.
%
%   MATLAB version by J. F. A. Madeira
%   November 7, 2025
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: 3
% - Number of objectives: 2
%   Bounds: x1 in [-5,5], x2 in [-5,5], x3 in [-5,5]
%
%

M = 2; % Number of objectives (fixed)

% Check dimension
n = length(x);
if n ~= 3
    error('Kursawe requires exactly 3 variables, %d provided', n);
end

% Ensure x is a column vector
x = x(:);

% Initialize objectives
f = zeros(M, 1);

% Objective functions
f(1) = 0;
for i = 1:n-1
    f(1) = f(1) - 10*exp(-0.2*sqrt(x(i)^2 + x(i+1)^2));
end

f(2) = 0;
for i = 1:n
    f(2) = f(2) + abs(x(i))^0.8 + 5*sin(x(i)^3);   % MOO v2: variant 5 sin(x^3); v1 of the collection: 5 sin(x)^3 (Kursawe 1991)
end

end
