function PB = dtlz6_k_22D()
%DTLZ6_K_22D  MOO Benchmark Suite v2: DTLZ6, n = 22, 3 objectives, pattern K, baseline.
%
% Copyright (C) 2026 J. F. A. Madeira
%
% Objectives F(z) = f(T(z)): f is the original problem (embedded below), T a coordinate-wise piecewise-affine
% bijection of the canonical interval. Continuous coordinates: values in the original box; ordered discrete:
% grid index 1..m (uniform grid); categorical: labels k<i>_1..k<i>_m. The reference Pareto front of this
% instance and its status are in catalogue.csv, not here.
% Variables: x1:K x2:K x3:K x4:K x5:K x6:K x7:K x8:K x9:K x10:K x11:K x12:K x13:K x14:K x15:K x16:K x17:K x18:K x19:K x20:K x21:K x22:K
% Usage: PB = dtlz6_k_22D(); F = PB.func_idx(PB.x0_idx);   % column vector of 3 objectives
%
lb = [0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];
ub = [1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0];
tk = [NaN NaN 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];   % knots of T: working value for continuous coordinates, canonical u for finite ones (NaN: affine)
tv = [NaN NaN 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];   % their images
m = 9;
vt = {'K','K','K','K','K','K','K','K','K','K','K','K','K','K','K','K','K','K','K','K','K','K'};
E = cell(1, 22);
E{1} = [4.0 7.0 6.0 1.0 9.0 3.0 5.0 8.0 2.0];   % label j -> grid node
E{2} = [6.0 9.0 1.0 8.0 3.0 5.0 7.0 2.0 4.0];   % label j -> grid node
E{3} = [5.0 7.0 8.0 3.0 9.0 6.0 1.0 2.0 4.0];   % label j -> grid node
E{4} = [8.0 6.0 9.0 3.0 5.0 1.0 2.0 4.0 7.0];   % label j -> grid node
E{5} = [3.0 5.0 9.0 7.0 1.0 2.0 4.0 6.0 8.0];   % label j -> grid node
E{6} = [7.0 5.0 3.0 1.0 9.0 4.0 6.0 8.0 2.0];   % label j -> grid node
E{7} = [6.0 4.0 8.0 2.0 9.0 5.0 7.0 1.0 3.0];   % label j -> grid node
E{8} = [9.0 8.0 7.0 2.0 4.0 6.0 1.0 3.0 5.0];   % label j -> grid node
E{9} = [8.0 6.0 9.0 3.0 5.0 1.0 2.0 4.0 7.0];   % label j -> grid node
E{10} = [8.0 5.0 3.0 7.0 1.0 2.0 4.0 6.0 9.0];   % label j -> grid node
E{11} = [7.0 5.0 3.0 9.0 2.0 4.0 6.0 8.0 1.0];   % label j -> grid node
E{12} = [5.0 2.0 7.0 8.0 9.0 4.0 6.0 1.0 3.0];   % label j -> grid node
E{13} = [9.0 8.0 7.0 2.0 4.0 6.0 1.0 3.0 5.0];   % label j -> grid node
E{14} = [4.0 6.0 2.0 9.0 8.0 1.0 3.0 5.0 7.0];   % label j -> grid node
E{15} = [8.0 2.0 6.0 4.0 1.0 3.0 5.0 7.0 9.0];   % label j -> grid node
E{16} = [4.0 8.0 6.0 9.0 2.0 3.0 5.0 7.0 1.0];   % label j -> grid node
E{17} = [5.0 2.0 7.0 8.0 9.0 4.0 6.0 1.0 3.0];   % label j -> grid node
E{18} = [9.0 8.0 7.0 2.0 4.0 6.0 1.0 3.0 5.0];   % label j -> grid node
E{19} = [4.0 1.0 6.0 7.0 9.0 2.0 3.0 5.0 8.0];   % label j -> grid node
E{20} = [5.0 9.0 3.0 7.0 1.0 2.0 4.0 6.0 8.0];   % label j -> grid node
E{21} = [4.0 8.0 6.0 9.0 2.0 3.0 5.0 7.0 1.0];   % label j -> grid node
E{22} = [6.0 9.0 1.0 8.0 3.0 5.0 7.0 2.0 4.0];   % label j -> grid node
ProblemData = cell(1, 22);
ProblemData{1} = arrayfun(@(j) sprintf('k1_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{2} = arrayfun(@(j) sprintf('k2_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{3} = arrayfun(@(j) sprintf('k3_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{4} = arrayfun(@(j) sprintf('k4_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{5} = arrayfun(@(j) sprintf('k5_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{6} = arrayfun(@(j) sprintf('k6_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{7} = arrayfun(@(j) sprintf('k7_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{8} = arrayfun(@(j) sprintf('k8_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{9} = arrayfun(@(j) sprintf('k9_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{10} = arrayfun(@(j) sprintf('k10_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{11} = arrayfun(@(j) sprintf('k11_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{12} = arrayfun(@(j) sprintf('k12_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{13} = arrayfun(@(j) sprintf('k13_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{14} = arrayfun(@(j) sprintf('k14_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{15} = arrayfun(@(j) sprintf('k15_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{16} = arrayfun(@(j) sprintf('k16_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{17} = arrayfun(@(j) sprintf('k17_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{18} = arrayfun(@(j) sprintf('k18_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{19} = arrayfun(@(j) sprintf('k19_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{20} = arrayfun(@(j) sprintf('k20_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{21} = arrayfun(@(j) sprintf('k21_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{22} = arrayfun(@(j) sprintf('k22_%d', j), (1:m)', 'UniformOutput', false);
PB.name = 'dtlz6_k_22D';
PB.base_problem = 'DTLZ6';
PB.suite = 'MOO Benchmark Suite v2';
PB.nvar = 22;
PB.nobj = 3;
PB.var_types = vt;
PB.pattern = 'K';
PB.strategy = 'baseline';
PB.cardinality = [9 9 9 9 9 9 9 9 9 9 9 9 9 9 9 9 9 9 9 9 9 9];
PB.lb = lb(:); PB.ub = ub(:);
PB.m = m;
PB.ProblemData = ProblemData;
PB.x0_idx = [9.0 4.0 1.0 1.0 7.0 7.0 4.0 5.0 8.0 4.0 7.0 2.0 9.0 5.0 5.0 3.0 5.0 4.0 6.0 9.0 1.0 4.0];   % protocol starting point (Halton)
D = struct('name', 'dtlz6_k_22D', 'n', 22, 'm', m, 'lb', lb(:), 'ub', ub(:), 'tk', tk(:), 'tv', tv(:));
D.vt = vt; D.E = E;
PB.func_idx = @(z) objective(z, D);
PB.decode = @(z) decode(z, D);
PB.idx2cell = @(z) idx2cell(z, D);
PB.cell2idx = @(xr) cell2idx(xr, D);
PB.func_F = @(xr) objective(cell2idx(xr, D), D);
end

function f = objective(z, D)
f = DTLZ6_orig(decode(z, D));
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
            x(i) = T_map(min(max(v, a), b), a, b, D.tk(i), a, b, D.tv(i)); continue
        case 'D'
            k = z(i); if k ~= round(k) || k < 1 || k > D.m, error('%s: x%d must be an integer in 1..%d.', D.name, i, D.m); end
            u = (k - 1) / (D.m - 1);
        otherwise
            k = z(i); if k ~= round(k) || k < 1 || k > D.m, error('%s: x%d must be a label index in 1..%d.', D.name, i, D.m); end
            u = (D.E{i}(k) - 1) / (D.m - 1);
    end
    x(i) = T_map(u, 0, 1, D.tk(i), a, b, D.tv(i));
end
end

function x = T_map(s, s0, s1, sk, a, b, xk)
% increasing piecewise-affine bijection [s0,s1] -> [a,b] through (sk, xk); affine when sk is NaN.
% Exact at the knot by equality only (no tolerance), so T stays strictly increasing.
if ~isnan(sk) && s == sk, x = xk; return; end
if s <= s0, x = a; return; end
if s >= s1, x = b; return; end
if isnan(sk) || sk <= s0 || sk >= s1
    if s0 == a && s1 == b, x = s; else, x = a + (s - s0) * (b - a) / (s1 - s0); end
elseif s < sk, x = a + (s - s0) * (xk - a) / (sk - s0);
else, x = xk + (s - sk) * (b - xk) / (s1 - sk);
end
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
function f = DTLZ6_orig(x)
%###############################################################################
%
%   As described by K. Deb, L. Thiele, M. Laumanns and E. Zitzler in "Scalable
%   Multi-Objective Optimization Test Problems", Congress on Evolutionary 
%   Computation (CEC'2002): 825-830, 2002.
%
%   Example DTLZ6.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%
%   MATLAB version by J. F. A. Madeira
%   November 7, 2025
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: n >= M (default n = 22 for M = 3)
% - Number of objectives: M = 3 (fixed)
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1], x11 in [0,1], x12 in [0,1], x13 in [0,1], x14 in [0,1], x15 in [0,1], x16 in [0,1], x17 in [0,1], x18 in [0,1], x19 in [0,1], x20 in [0,1], x21 in [0,1], x22 in [0,1]
%
%


% Fixed parameters for DTLZ6
M = 3;  % Number of objectives (fixed)
n = length(x);

% Check minimum dimension
if n < M
    error('DTLZ6 requires n >= M, but n = %d and M = %d', n, M);
end

% Calculate k (number of variables in g function)
k = n - M + 1;

% Ensure x is a column vector
x = x(:);

% Initialize objectives
f = zeros(M, 1);

% Calculate g(x)
sum_term = 0;
for i = M:n
    sum_term = sum_term + x(i);
end
gx = 1 + (9/k) * sum_term;

% Calculate objectives
% f1 to f(M-1)
for i = 1:(M-1)
    f(i) = x(i);
end

% fM
sum_term = 0;
for i = 1:(M-1)
    sum_term = sum_term + (x(i)/(1 + gx)) * (1 + sin(3*pi*x(i)));
end
f(M) = (1 + gx) * (M - sum_term);

end
