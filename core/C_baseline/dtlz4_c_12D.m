function PB = dtlz4_c_12D()
%DTLZ4_C_12D  MOO Benchmark Suite v2: DTLZ4, n = 12, 3 objectives, pattern C, baseline.
%
% Copyright (C) 2026 J. F. A. Madeira
%
% Objectives F(z) = f(T(z)): f is the original problem (embedded below), T a coordinate-wise piecewise-affine
% bijection of the canonical interval. Continuous coordinates: values in the original box; ordered discrete:
% grid index 1..m (uniform grid); categorical: labels k<i>_1..k<i>_m. The reference Pareto front of this
% instance and its status are in catalogue.csv, not here.
% Variables: x1:C x2:C x3:C x4:C x5:C x6:C x7:C x8:C x9:C x10:C x11:C x12:C
% Usage: PB = dtlz4_c_12D(); F = PB.func_idx(PB.x0_idx);   % column vector of 3 objectives
%
lb = [0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];
ub = [1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0];
tk = [NaN NaN 0.21652949245541836 0.38319615912208504 0.7498628257887516 0.27208504801097394 0.6387517146776407 0.8054183813443072 0.17949245541838132 0.346159122085048 0.7128257887517147 0.2350480109739369];   % knots of T: working value for continuous coordinates, canonical u for finite ones (NaN: affine)
tv = [NaN NaN 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5];   % their images
m = 0;
vt = {'C','C','C','C','C','C','C','C','C','C','C','C'};
E = cell(1, 12);
ProblemData = cell(1, 12);
ProblemData{1} = [lb(1); ub(1)];
ProblemData{2} = [lb(2); ub(2)];
ProblemData{3} = [lb(3); ub(3)];
ProblemData{4} = [lb(4); ub(4)];
ProblemData{5} = [lb(5); ub(5)];
ProblemData{6} = [lb(6); ub(6)];
ProblemData{7} = [lb(7); ub(7)];
ProblemData{8} = [lb(8); ub(8)];
ProblemData{9} = [lb(9); ub(9)];
ProblemData{10} = [lb(10); ub(10)];
ProblemData{11} = [lb(11); ub(11)];
ProblemData{12} = [lb(12); ub(12)];
PB.name = 'dtlz4_c_12D';
PB.base_problem = 'DTLZ4';
PB.suite = 'MOO Benchmark Suite v2';
PB.nvar = 12;
PB.nobj = 3;
PB.var_types = vt;
PB.pattern = 'C';
PB.strategy = 'baseline';
PB.cardinality = [Inf Inf Inf Inf Inf Inf Inf Inf Inf Inf Inf Inf];
PB.lb = lb(:); PB.ub = ub(:);
PB.m = m;
PB.ProblemData = ProblemData;
PB.x0_idx = [0.25830078125 0.3886602652034751 0.14911999999999997 0.7388588088296543 0.09767092411720511 0.8784706417842514 0.1632403826582536 0.3688584341740778 0.3933590860524369 0.5957603837795727 0.16548622067067234 0.4806428049671293];   % protocol starting point (Halton)
D = struct('name', 'dtlz4_c_12D', 'n', 12, 'm', m, 'lb', lb(:), 'ub', ub(:), 'tk', tk(:), 'tv', tv(:));
D.vt = vt; D.E = E;
PB.func_idx = @(z) objective(z, D);
PB.decode = @(z) decode(z, D);
PB.idx2cell = @(z) idx2cell(z, D);
PB.cell2idx = @(xr) cell2idx(xr, D);
PB.func_F = @(xr) objective(cell2idx(xr, D), D);
end

function f = objective(z, D)
f = DTLZ4_orig(decode(z, D));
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
function f = DTLZ4_orig(x)
%###############################################################################
%
%   As described by K. Deb, L. Thiele, M. Laumanns and E. Zitzler in "Scalable
%   Multi-Objective Optimization Test Problems", Congress on Evolutionary 
%   Computation (CEC'2002): 825-830, 2002.
%
%   Example DTLZ4.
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
% - Number of variables: n >= M (default n = 12 for M = 3)
% - Number of objectives: M = 3 (fixed)
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1], x11 in [0,1], x12 in [0,1]
%
%


% Fixed parameters for DTLZ4
M = 3;  % Number of objectives (fixed)
n = length(x);

% Check minimum dimension
if n < M
    error('DTLZ4 requires n >= M, but n = %d and M = %d', n, M);
end

% Calculate k (number of variables in g function)
k = n - M + 1;

% Ensure x is a column vector
x = x(:);

% Parameter
alpha = 100;

% Initialize objectives
f = zeros(M, 1);

% Transform variables
y = x.^alpha;

% Calculate g(x)
gx = 0;
for i = M:n
    gx = gx + (x(i) - 0.5)^2;   % canonical DTLZ4: g on x (v1 of the collection: on x^100)
end

% Calculate objectives
% f1
prod_term = 1;
for j = 1:(M-1)
    prod_term = prod_term * cos(0.5*pi*y(j));
end
f(1) = (1 + gx) * prod_term;

% f2 to fM
for i = 2:M
    prod_term = 1;
    for j = 1:(M-i)
        prod_term = prod_term * cos(0.5*pi*y(j));
    end
    f(i) = (1 + gx) * prod_term * sin(0.5*pi*y(M-i+1));
end

end
