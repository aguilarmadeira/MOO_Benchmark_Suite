function PB = mop2_ck_4D()
%MOP2_CK_4D  MOO Benchmark Suite v2: MOP2, n = 4, 2 objectives, pattern CK, baseline.
%
% Copyright (C) 2026 J. F. A. Madeira
%
% Objectives F(z) = f(T(z)): f is the original problem (embedded below), T a coordinate-wise increasing
% piecewise-affine bijection of the canonical interval. Continuous coordinates: values in the original box;
% ordered discrete: grid index 1..m (uniform grid); categorical: labels k<i>_1..k<i>_m. The reference Pareto
% front of this instance and its status are in catalogue.csv, not here.
% Variables: x1:C x2:K x3:C x4:K
% Usage: PB = mop2_ck_4D(); F = PB.func_idx(PB.x0_idx);   % column vector of 2 objectives
%
lb = [-4.0 -4.0 -4.0 -4.0];
ub = [4.0 4.0 4.0 4.0];
tk = [-2.694833104709648 0.0; 0.5 0.6933333333333334; -1.3614997713763142 0.0; 0.5 0.64];   % knots of T (rows: coordinates; working value for continuous, canonical u for finite)
tv = [-0.2934156378600823 0.10658436213991773; -0.6934156378600823 -0.2934156378600823; -0.2934156378600823 0.10658436213991773; -0.6934156378600823 -0.2934156378600823];   % their images
m = 151;
vt = {'C','K','C','K'};
E = cell(1, 4);
E{2} = [61.0 132.0 27.0 32.0 94.0 80.0 148.0 109.0 119.0 52.0 73.0 44.0 88.0 56.0 33.0 86.0 117.0 38.0 107.0 60.0 70.0 47.0 63.0 53.0 78.0 120.0 25.0 5.0 150.0 83.0 140.0 46.0 7.0 14.0 21.0 65.0 111.0 2.0 10.0 89.0 134.0 35.0 93.0 58.0 22.0 145.0 41.0 68.0 72.0 26.0 102.0 115.0 98.0 19.0 139.0 66.0 76.0 12.0 92.0 124.0 151.0 81.0 138.0 16.0 97.0 129.0 57.0 118.0 20.0 84.0 100.0 64.0 143.0 114.0 39.0 91.0 142.0 103.0 29.0 149.0 131.0 121.0 128.0 122.0 51.0 101.0 147.0 127.0 112.0 144.0 136.0 74.0 4.0 137.0 42.0 110.0 82.0 8.0 28.0 49.0 130.0 90.0 13.0 34.0 55.0 135.0 99.0 18.0 40.0 125.0 85.0 108.0 1.0 24.0 48.0 71.0 95.0 6.0 30.0 54.0 79.0 104.0 11.0 36.0 62.0 141.0 113.0 17.0 43.0 69.0 146.0 123.0 23.0 50.0 77.0 105.0 133.0 3.0 31.0 59.0 87.0 116.0 9.0 37.0 67.0 96.0 126.0 15.0 45.0 75.0 106.0];   % label j -> grid node
E{4} = [148.0 59.0 131.0 136.0 21.0 115.0 93.0 28.0 134.0 34.0 95.0 4.0 122.0 107.0 137.0 40.0 106.0 97.0 54.0 24.0 117.0 94.0 55.0 20.0 112.0 60.0 61.0 138.0 62.0 25.0 76.0 46.0 74.0 53.0 127.0 84.0 52.0 19.0 48.0 68.0 90.0 14.0 67.0 32.0 75.0 8.0 99.0 104.0 83.0 79.0 151.0 11.0 129.0 78.0 64.0 101.0 15.0 123.0 39.0 69.0 6.0 18.0 92.0 45.0 113.0 86.0 102.0 36.0 108.0 143.0 111.0 27.0 42.0 145.0 85.0 2.0 110.0 33.0 49.0 66.0 126.0 141.0 38.0 140.0 130.0 9.0 26.0 103.0 133.0 120.0 13.0 31.0 50.0 70.0 150.0 116.0 132.0 57.0 77.0 125.0 3.0 121.0 44.0 135.0 87.0 7.0 146.0 142.0 73.0 96.0 12.0 35.0 147.0 81.0 105.0 17.0 41.0 65.0 89.0 114.0 23.0 47.0 72.0 98.0 124.0 5.0 30.0 56.0 82.0 144.0 10.0 37.0 63.0 91.0 118.0 16.0 43.0 71.0 100.0 128.0 22.0 51.0 80.0 109.0 139.0 29.0 58.0 88.0 119.0 149.0 1.0];   % label j -> grid node
ProblemData = cell(1, 4);
ProblemData{1} = [lb(1); ub(1)];
ProblemData{2} = arrayfun(@(j) sprintf('k2_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{3} = [lb(3); ub(3)];
ProblemData{4} = arrayfun(@(j) sprintf('k4_%d', j), (1:m)', 'UniformOutput', false);
PB.name = 'mop2_ck_4D';
PB.base_problem = 'MOP2';
PB.suite = 'MOO Benchmark Suite v2';
PB.nvar = 4;
PB.nobj = 2;
PB.var_types = vt;
PB.pattern = 'CK';
PB.strategy = 'baseline';
PB.cardinality = [Inf 151 Inf 151];
PB.lb = lb(:); PB.ub = ub(:);
PB.m = m;
PB.ProblemData = ProblemData;
PB.x0_idx = [2.34765625 127.0 -3.05024 94.0];   % protocol starting point (Halton)
D = struct('name', 'mop2_ck_4D', 'n', 4, 'm', m, 'lb', lb(:), 'ub', ub(:));
D.tk = tk; D.tv = tv; D.vt = vt; D.E = E;
PB.func_idx = @(z) objective(z, D);
PB.decode = @(z) decode(z, D);
PB.idx2cell = @(z) idx2cell(z, D);
PB.cell2idx = @(xr) cell2idx(xr, D);
PB.func_F = @(xr) objective(cell2idx(xr, D), D);
end

function f = objective(z, D)
f = MOP2_orig(decode(z, D));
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
function f = MOP2_orig(x)
% MOP2 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example MOP2, Van Veldhuizen's test suite.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2010.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
% Problem characteristics:
% - Number of variables: 4
% - Number of objectives: 2
%   Bounds: x1 in [-4,4], x2 in [-4,4], x3 in [-4,4], x4 in [-4,4]
%
%
%   Input: x is a 4-dimensional vector
%   Output: f is a 2-dimensional vector with the function values

% Number of variables
n = 4;

% Objective function 1
sum1 = 0;
for i = 1:n
    sum1 = sum1 + (x(i) - 1/sqrt(n))^2;
end
f1 = 1 - exp(-sum1);

% Objective function 2
sum2 = 0;
for i = 1:n
    sum2 = sum2 + (x(i) + 1/sqrt(n))^2;
end
f2 = 1 - exp(-sum2);

% Vector of objective functions
f = [f1; f2];

% There are no inequality constraints in this problem

end
