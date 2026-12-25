function PB = zdt4_c_10D()
%ZDT4_C_10D  MOO Benchmark Suite v2: ZDT4, n = 10, 2 objectives, pattern C, baseline.
%
% Copyright (C) 2026 J. F. A. Madeira
%
% Objectives F(z) = f(T(z)): f is the original problem (embedded below), T a coordinate-wise piecewise-affine
% bijection of the canonical interval. Continuous coordinates: values in the original box; ordered discrete:
% grid index 1..m (uniform grid); categorical: labels k<i>_1..k<i>_m. The reference Pareto front of this
% instance and its status are in catalogue.csv, not here.
% Variables: x1:C x2:C x3:C x4:C x5:C x6:C x7:C x8:C x9:C x10:C
% Usage: PB = zdt4_c_10D(); F = PB.func_idx(PB.x0_idx);   % column vector of 2 objectives
%
lb = [0.0 -5.0 -5.0 -5.0 -5.0 -5.0 -5.0 -5.0 -5.0 -5.0];
ub = [1.0 5.0 5.0 5.0 5.0 5.0 5.0 5.0 5.0 5.0];
tk = [NaN -2.382030178326475 1.2846364883401922 2.951303155006859 -3.3079561042524004 -1.6412894375857339 2.0253772290809335 -2.752400548696845 -1.085733882030179 2.580932784636487];   % knots of T: working value for continuous coordinates, canonical u for finite ones (NaN: affine)
tv = [NaN 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];   % their images
m = 0;
vt = {'C','C','C','C','C','C','C','C','C','C'};
E = cell(1, 10);
ProblemData = cell(1, 10);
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
PB.name = 'zdt4_c_10D';
PB.base_problem = 'ZDT4';
PB.suite = 'MOO Benchmark Suite v2';
PB.nvar = 10;
PB.nobj = 2;
PB.var_types = vt;
PB.pattern = 'C';
PB.strategy = 'baseline';
PB.cardinality = [Inf Inf Inf Inf Inf Inf Inf Inf Inf Inf];
PB.lb = lb(:); PB.ub = ub(:);
PB.m = m;
PB.ProblemData = ProblemData;
PB.x0_idx = [0.03173828125 3.4133516232281647 -3.6688 0.9308621407746775 1.010518407212623 -4.854346836595357 -2.8831671076735192 2.8145502259804633 -2.409386044217967 3.6924433146090454];   % protocol starting point (Halton)
D = struct('name', 'zdt4_c_10D', 'n', 10, 'm', m, 'lb', lb(:), 'ub', ub(:), 'tk', tk(:), 'tv', tv(:));
D.vt = vt; D.E = E;
PB.func_idx = @(z) objective(z, D);
PB.decode = @(z) decode(z, D);
PB.idx2cell = @(z) idx2cell(z, D);
PB.cell2idx = @(xr) cell2idx(xr, D);
PB.func_F = @(xr) objective(cell2idx(xr, D), D);
end

function f = objective(z, D)
f = ZDT4_orig(decode(z, D));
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
function f = ZDT4_orig(x)
% ZDT4 function
%
%   As described by E. Zitzler, K. Deb, and L. Thiele in "Comparison of
%   Multiobjective Evolutionary Algorithms: Empirical Results", Evolutionary 
%   Computation 8(2): 173-195, 2000
%
%   Example T4.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2010.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a m-dimensional vector, where m = 10
%
%   Problem characteristics:
%   m = 10 variables; 2 objectives.
%   Variable x1 in [0,1]; variables x2..x10 in [-5,5].
%   Bounds: x1 in [0,1], x2 in [-5,5], x3 in [-5,5], x4 in [-5,5], x5 in [-5,5], x6 in [-5,5], x7 in [-5,5], x8 in [-5,5], x9 in [-5,5], x10 in [-5,5]
%
%   Output: f is a 2-dimensional vector with the function values

% Parameters
m = 10;
pi = 4*atan(1);

% Objective function 1
f1 = x(1);

% Calculate g(x) - Multimodal with many local optima
gx = 1 + 10*(m-1) + sum(x(2:m).^2 - 10*cos(4*pi*x(2:m)));

% Calculate h - Similar to ZDT1
h = 1 - sqrt(f1/gx);

% Objective function 2
f2 = gx * h;

% Vector of objective functions
f = [f1; f2];


% Note that this problem has different bounds:
% 0 <= x(1) <= 1
% -5 <= x(i) <= 5 for i=2,...,m

end
