function PB = zlt1_c_10D()
%ZLT1_C_10D  MOO Benchmark Suite v2: ZLT1, n = 10, 3 objectives, pattern C, baseline.
%
% Copyright (C) 2026 J. F. A. Madeira
%
% Objectives F(z) = f(T(z)): f is the original problem (embedded below), T a coordinate-wise increasing
% piecewise-affine bijection of the canonical interval. Continuous coordinates: values in the original box;
% ordered discrete: grid index 1..m (uniform grid); categorical: labels k<i>_1..k<i>_m. The reference Pareto
% front of this instance and its status are in catalogue.csv, not here.
% Variables: x1:C x2:C x3:C x4:C x5:C x6:C x7:C x8:C x9:C x10:C
% Usage: PB = zlt1_c_10D(); F = PB.func_idx(PB.x0_idx);   % column vector of 3 objectives
%
lb = [-1000.0 -1000.0 -1000.0 -1000.0 -1000.0 -1000.0 -1000.0 -1000.0 -1000.0 -1000.0];
ub = [1000.0 1000.0 1000.0 1000.0 1000.0 1000.0 1000.0 1000.0 1000.0 1000.0];
tk = [-579.721 -159.44200000000012 90.55799999999999 340.558 590.558 840.558 920.2789999999998; -717.789 -435.578 -185.57799999999997 64.42200000000003 314.422 564.422 782.211; -807.268 -614.536 -364.53599999999994 -114.53599999999994 135.46399999999994 385.46399999999994 692.732; -218.606 562.788 635.6566666666668 708.5253333333335 781.3940000000002 854.2626666666665 927.1313333333333; -453.082 93.83600000000001 244.86333333333346 395.8906666666667 546.9180000000001 697.9453333333331 848.9726666666666; -577.367 -154.73400000000004 37.72166666666658 230.1773333333333 422.6329999999998 615.0886666666665 807.5443333333333; -794.03 -588.06 -323.3833333333333 -58.706666666666706 205.9699999999998 470.64666666666676 735.3233333333333; -594.216 -188.43200000000002 9.6400000000001 207.712 405.7840000000001 603.856 801.9280000000001; -365.895 268.21000000000004 390.1750000000002 512.1400000000001 634.105 756.0699999999999 878.0350000000001; -776.4300000000001 -552.86 -294.05000000000007 -35.24000000000001 223.56999999999994 482.3800000000001 741.19];   % knots of T (rows: coordinates; working value for continuous, canonical u for finite)
tv = [-1.0 0.0 0.25 0.5 0.75 1.0 2.0; -1.0 0.0 0.25 0.5 0.75 1.0 2.0; -1.0 0.0 0.25 0.5 0.75 1.0 2.0; -1.0 0.0 0.25 0.5 0.75 1.0 2.0; -1.0 0.0 0.25 0.5 0.75 1.0 2.0; -1.0 0.0 0.25 0.5 0.75 1.0 2.0; -1.0 0.0 0.25 0.5 0.75 1.0 2.0; -1.0 0.0 0.25 0.5 0.75 1.0 2.0; -1.0 0.0 0.25 0.5 0.75 1.0 2.0; -1.0 0.0 0.25 0.5 0.75 1.0 2.0];   % their images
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
PB.name = 'zlt1_c_10D';
PB.base_problem = 'ZLT1';
PB.suite = 'MOO Benchmark Suite v2';
PB.nvar = 10;
PB.nobj = 3;
PB.var_types = vt;
PB.pattern = 'C';
PB.strategy = 'baseline';
PB.cardinality = [Inf Inf Inf Inf Inf Inf Inf Inf Inf Inf];
PB.lb = lb(:); PB.ub = ub(:);
PB.m = m;
PB.ProblemData = ProblemData;
PB.x0_idx = [-868.1640625 -839.0489254686786 -953.92 -500.20824656393177 426.1320948022676 26.85480200273105 787.9096275188276 574.5735529960634 -443.741267362538 -852.3924720160728];   % protocol starting point (Halton)
D = struct('name', 'zlt1_c_10D', 'n', 10, 'm', m, 'lb', lb(:), 'ub', ub(:));
D.tk = tk; D.tv = tv; D.vt = vt; D.E = E;
PB.func_idx = @(z) objective(z, D);
PB.decode = @(z) decode(z, D);
PB.idx2cell = @(z) idx2cell(z, D);
PB.cell2idx = @(xr) cell2idx(xr, D);
PB.func_F = @(xr) objective(cell2idx(xr, D), D);
end

function f = objective(z, D)
f = ZLT1_orig(decode(z, D));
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
function f = ZLT1_orig(x)
% ZLT1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example ZLT1, see the previous cited paper for the original reference.
%
%   In the above paper the number of variables was set equal to 100. 
%   We selected n=10 as default.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a n-dimensional vector, where n = 10
%
%   Problem characteristics:
%   n = 10 variables; M = 3 objectives.
%   Bounds: x1 in [-1000,1000], x2 in [-1000,1000], x3 in [-1000,1000], x4 in [-1000,1000], x5 in [-1000,1000], x6 in [-1000,1000], x7 in [-1000,1000], x8 in [-1000,1000], x9 in [-1000,1000], x10 in [-1000,1000]
%
%   Output: f is a M-dimensional vector (M=3) with the function values

% Parameters
n = 10;  % number of variables
M = 3;   % number of objective functions

% Initialize the vector of objective functions
f = zeros(M, 1);

% Calculate the M objective functions
for m = 1:M
    % Main term: (x_m - 1)^2
    f(m) = (x(m) - 1)^2;
    
    % Add the squares of all the other variables
    for i = 1:n
        if i ~= m
            f(m) = f(m) + x(i)^2;
        end
    end
end

% There are no inequality constraints in this problem

end
