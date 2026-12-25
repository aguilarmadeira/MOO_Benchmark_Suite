function PB = dtlz1n2_k_2D()
%DTLZ1N2_K_2D  MOO Benchmark Suite v2: DTLZ1n2, n = 2, 2 objectives, pattern K, baseline.
%
% Copyright (C) 2026 J. F. A. Madeira
%
% Objectives F(z) = f(T(z)): f is the original problem (embedded below), T a coordinate-wise piecewise-affine
% bijection of the canonical interval. Continuous coordinates: values in the original box; ordered discrete:
% grid index 1..m (uniform grid); categorical: labels k<i>_1..k<i>_m. The reference Pareto front of this
% instance and its status are in catalogue.csv, not here.
% Variables: x1:K x2:K
% Usage: PB = dtlz1n2_k_2D(); F = PB.func_idx(PB.x0_idx);   % column vector of 2 objectives
%
lb = [0.0 0.0];
ub = [1.0 1.0];
tk = [NaN 0.23333333333333334];   % knots of T: working value for continuous coordinates, canonical u for finite ones (NaN: affine)
tv = [NaN 0.5];   % their images
m = 151;
vt = {'K','K'};
E = cell(1, 2);
E{1} = [71.0 65.0 11.0 32.0 26.0 22.0 130.0 108.0 37.0 117.0 86.0 63.0 106.0 29.0 103.0 45.0 148.0 27.0 135.0 105.0 43.0 14.0 19.0 102.0 87.0 107.0 18.0 41.0 101.0 98.0 116.0 95.0 47.0 5.0 131.0 58.0 56.0 83.0 7.0 15.0 51.0 93.0 81.0 119.0 10.0 20.0 112.0 126.0 3.0 88.0 143.0 90.0 97.0 122.0 89.0 123.0 110.0 78.0 79.0 75.0 33.0 136.0 60.0 129.0 141.0 150.0 53.0 67.0 144.0 16.0 125.0 115.0 146.0 124.0 21.0 36.0 140.0 68.0 9.0 120.0 96.0 59.0 76.0 104.0 30.0 48.0 66.0 84.0 113.0 35.0 54.0 73.0 92.0 4.0 114.0 42.0 111.0 127.0 149.0 28.0 49.0 151.0 132.0 13.0 34.0 55.0 77.0 99.0 134.0 40.0 62.0 85.0 138.0 23.0 46.0 70.0 94.0 133.0 1.0 25.0 50.0 74.0 137.0 6.0 145.0 57.0 82.0 142.0 12.0 38.0 64.0 147.0 118.0 17.0 44.0 72.0 100.0 128.0 24.0 52.0 80.0 109.0 139.0 2.0 31.0 61.0 91.0 121.0 8.0 39.0 69.0];   % label j -> grid node
E{2} = [61.0 58.0 27.0 74.0 32.0 121.0 15.0 112.0 30.0 33.0 92.0 129.0 126.0 28.0 118.0 86.0 102.0 144.0 93.0 140.0 14.0 47.0 95.0 53.0 101.0 54.0 147.0 4.0 10.0 131.0 59.0 46.0 52.0 135.0 21.0 65.0 111.0 113.0 73.0 108.0 50.0 35.0 110.0 123.0 22.0 145.0 41.0 68.0 116.0 26.0 90.0 136.0 8.0 89.0 119.0 66.0 150.0 11.0 23.0 36.0 107.0 81.0 138.0 148.0 82.0 42.0 57.0 6.0 20.0 84.0 115.0 64.0 98.0 94.0 39.0 120.0 71.0 103.0 99.0 149.0 142.0 79.0 17.0 104.0 137.0 69.0 87.0 1.0 19.0 132.0 122.0 75.0 5.0 133.0 43.0 125.0 83.0 143.0 29.0 49.0 130.0 91.0 13.0 34.0 56.0 77.0 100.0 128.0 40.0 63.0 85.0 109.0 2.0 25.0 48.0 72.0 96.0 7.0 139.0 55.0 80.0 105.0 12.0 37.0 62.0 141.0 114.0 18.0 44.0 70.0 146.0 124.0 24.0 51.0 78.0 151.0 134.0 3.0 31.0 60.0 88.0 117.0 9.0 38.0 67.0 97.0 127.0 16.0 45.0 76.0 106.0];   % label j -> grid node
ProblemData = cell(1, 2);
ProblemData{1} = arrayfun(@(j) sprintf('k1_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{2} = arrayfun(@(j) sprintf('k2_%d', j), (1:m)', 'UniformOutput', false);
PB.name = 'dtlz1n2_k_2D';
PB.base_problem = 'DTLZ1n2';
PB.suite = 'MOO Benchmark Suite v2';
PB.nvar = 2;
PB.nobj = 2;
PB.var_types = vt;
PB.pattern = 'K';
PB.strategy = 'baseline';
PB.cardinality = [151 151];
PB.lb = lb(:); PB.ub = ub(:);
PB.m = m;
PB.ProblemData = ProblemData;
PB.x0_idx = [140.0 121.0];   % protocol starting point (Halton)
D = struct('name', 'dtlz1n2_k_2D', 'n', 2, 'm', m, 'lb', lb(:), 'ub', ub(:), 'tk', tk(:), 'tv', tv(:));
D.vt = vt; D.E = E;
PB.func_idx = @(z) objective(z, D);
PB.decode = @(z) decode(z, D);
PB.idx2cell = @(z) idx2cell(z, D);
PB.cell2idx = @(xr) cell2idx(xr, D);
PB.func_F = @(xr) objective(cell2idx(xr, D), D);
end

function f = objective(z, D)
f = DTLZ1n2_orig(decode(z, D));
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
function f = DTLZ1n2_orig(x)
%###############################################################################
%
%   As described by K. Deb, L. Thiele, M. Laumanns and E. Zitzler in "Scalable
%   Multi-Objective Optimization Test Problems", Congress on Evolutionary
%   Computation (CEC'2002): 825-830, 2002.
%
%   Example DTLZ1 with M=2 and n=2.
%
%   CORRECTED VERSION - November 2025
%   CORRECTION: Restored multimodal g(x) with cosine term to match the
%   canonical DTLZ1 definition (Deb et al. 2002) and the AMPL .mod source.
%   DTLZ1 and DTLZ3 share the same multimodal g(x); they differ only in the objective functions (DTLZ1 linear simplex, DTLZ3 spherical).
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2010.
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: 2 (fixed)
% - Number of objectives: 2 (fixed)
%   Bounds: x1 in [0,1], x2 in [0,1]
%
% - Pareto front: Linear with f1 + f2 = 0.5, fi in [0, 0.5]
%

n = length(x);
if n ~= 2
    error('DTLZ1n2 requires exactly 2 variables, %d provided', n);
end

% Fixed parameters for this problem
M = 2;  % Number of objectives (fixed for DTLZ1n2)
k = n - M + 1;  % k = 2 - 2 + 1 = 1

% Ensure x is a column vector
x = x(:);

% Initialize objectives
f = zeros(M, 1);

% Calculate g(x) - MULTIMODAL (canonical DTLZ1, matches AMPL .mod)
% NOTE: DTLZ1 and DTLZ3 share the SAME multimodal g(x) (with cosine term).
% They differ only in the objective functions: DTLZ1 uses linear products of
% x(j) with factor 0.5 (linear simplex front); DTLZ3 uses cos(0.5*pi*x(j))
% (spherical front).
sum_term = 0;
for i = M:n
    sum_term = sum_term + ((x(i)-0.5)^2 - cos(20*pi*(x(i)-0.5)));
end
gx = 100 * (k + sum_term);

% Alternative vectorized implementation:
% gx = 100 * (k + sum((x(M:n) - 0.5).^2 - cos(20*pi*(x(M:n) - 0.5))));

% Calculate objectives
% f1
prod_term = 1;
for j = 1:(M-1)
    prod_term = prod_term * x(j);
end
f(1) = 0.5 * (1 + gx) * prod_term;

% f2
f(2) = 0.5 * (1 + gx) * (1 - x(1));

end
