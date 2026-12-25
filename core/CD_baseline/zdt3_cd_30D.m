function PB = zdt3_cd_30D()
%ZDT3_CD_30D  MOO Benchmark Suite v2: ZDT3, n = 30, 2 objectives, pattern CD, baseline.
%
% Copyright (C) 2026 J. F. A. Madeira
%
% Objectives F(z) = f(T(z)): f is the original problem (embedded below), T a coordinate-wise piecewise-affine
% bijection of the canonical interval. Continuous coordinates: values in the original box; ordered discrete:
% grid index 1..m (uniform grid); categorical: labels k<i>_1..k<i>_m. The reference Pareto front of this
% instance and its status are in catalogue.csv, not here.
% Variables: x1:C x2:D x3:C x4:D x5:C x6:D x7:C x8:D x9:C x10:D x11:C x12:D x13:C x14:D x15:C x16:D x17:C x18:D x19:C x20:D x21:C x22:D x23:C x24:D x25:C x26:D x27:C x28:D x29:C x30:D
% Usage: PB = zdt3_cd_30D(); F = PB.func_idx(PB.x0_idx);   % column vector of 2 objectives
%
lb = [0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];
ub = [1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0];
tk = [NaN 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];   % knots of T: working value for continuous coordinates, canonical u for finite ones (NaN: affine)
tv = [NaN 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];   % their images
m = 9;
vt = {'C','D','C','D','C','D','C','D','C','D','C','D','C','D','C','D','C','D','C','D','C','D','C','D','C','D','C','D','C','D'};
E = cell(1, 30);
ProblemData = cell(1, 30);
ProblemData{1} = [lb(1); ub(1)];
ProblemData{2} = {(1:m)'};
ProblemData{3} = [lb(3); ub(3)];
ProblemData{4} = {(1:m)'};
ProblemData{5} = [lb(5); ub(5)];
ProblemData{6} = {(1:m)'};
ProblemData{7} = [lb(7); ub(7)];
ProblemData{8} = {(1:m)'};
ProblemData{9} = [lb(9); ub(9)];
ProblemData{10} = {(1:m)'};
ProblemData{11} = [lb(11); ub(11)];
ProblemData{12} = {(1:m)'};
ProblemData{13} = [lb(13); ub(13)];
ProblemData{14} = {(1:m)'};
ProblemData{15} = [lb(15); ub(15)];
ProblemData{16} = {(1:m)'};
ProblemData{17} = [lb(17); ub(17)];
ProblemData{18} = {(1:m)'};
ProblemData{19} = [lb(19); ub(19)];
ProblemData{20} = {(1:m)'};
ProblemData{21} = [lb(21); ub(21)];
ProblemData{22} = {(1:m)'};
ProblemData{23} = [lb(23); ub(23)];
ProblemData{24} = {(1:m)'};
ProblemData{25} = [lb(25); ub(25)];
ProblemData{26} = {(1:m)'};
ProblemData{27} = [lb(27); ub(27)];
ProblemData{28} = {(1:m)'};
ProblemData{29} = [lb(29); ub(29)];
ProblemData{30} = {(1:m)'};
PB.name = 'zdt3_cd_30D';
PB.base_problem = 'ZDT3';
PB.suite = 'MOO Benchmark Suite v2';
PB.nvar = 30;
PB.nobj = 2;
PB.var_types = vt;
PB.pattern = 'CD';
PB.strategy = 'baseline';
PB.cardinality = [Inf 9 Inf 9 Inf 9 Inf 9 Inf 9 Inf 9 Inf 9 Inf 9 Inf 9 Inf 9 Inf 9 Inf 9 Inf 9 Inf 9 Inf 9];
PB.lb = lb(:); PB.ub = ub(:);
PB.m = m;
PB.ProblemData = ProblemData;
PB.x0_idx = [0.31298828125 8.0 0.8531200000000001 7.0 0.05559729526671676 5.0 0.8552819051496031 5.0 0.9963014711925702 6.0 0.35695344231479303 9.0 0.23438429506246283 1.0 0.009959257582616569 5.0 0.530307382935938 9.0 0.4361773223435063 6.0 0.1670106961906549 2.0 0.45957323268979533 6.0 0.6608566266340737 3.0 0.03977754736544443 6.0 0.4869960441040317 2.0];   % protocol starting point (Halton)
D = struct('name', 'zdt3_cd_30D', 'n', 30, 'm', m, 'lb', lb(:), 'ub', ub(:), 'tk', tk(:), 'tv', tv(:));
D.vt = vt; D.E = E;
PB.func_idx = @(z) objective(z, D);
PB.decode = @(z) decode(z, D);
PB.idx2cell = @(z) idx2cell(z, D);
PB.cell2idx = @(xr) cell2idx(xr, D);
PB.func_F = @(xr) objective(cell2idx(xr, D), D);
end

function f = objective(z, D)
f = ZDT3_orig(decode(z, D));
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
function f = ZDT3_orig(x)
% ZDT3 function
%
%   As described by E. Zitzler, K. Deb, and L. Thiele in "Comparison of
%   Multiobjective Evolutionary Algorithms: Empirical Results", Evolutionary 
%   Computation 8(2): 173-195, 2000
%
%   Example T3.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2010.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a m-dimensional vector, where m = 30
%
%   Problem characteristics:
%   m = 30 variables; 2 objectives.
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1], x11 in [0,1], x12 in [0,1], x13 in [0,1], x14 in [0,1], x15 in [0,1], x16 in [0,1], x17 in [0,1], x18 in [0,1], x19 in [0,1], x20 in [0,1], x21 in [0,1], x22 in [0,1], x23 in [0,1], x24 in [0,1], x25 in [0,1], x26 in [0,1], x27 in [0,1], x28 in [0,1], x29 in [0,1], x30 in [0,1]
%
%   Output: f is a 2-dimensional vector with the function values

% Parameters
m = 30;
pi = 4*atan(1);

% Objective function 1
f1 = x(1);

% Calculate g(x)
gx = 1 + 9/(m-1) * sum(x(2:m));

% Calculate h - Note that it differs from ZDT1 and ZDT2: it includes a sine term
h = 1 - sqrt(f1/gx) - (f1/gx)*sin(10*pi*f1);

% Objective function 2
f2 = gx * h;

% Vector of objective functions
f = [f1; f2];


end
