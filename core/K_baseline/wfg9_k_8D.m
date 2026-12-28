function PB = wfg9_k_8D()
%WFG9_K_8D  MOO Benchmark Suite v2: WFG9, n = 8, 3 objectives, pattern K, baseline.
%
% Copyright (C) 2026 J. F. A. Madeira
%
% Objectives F(z) = f(T(z)): f is the original problem (embedded below), T a coordinate-wise piecewise-affine
% bijection of the canonical interval. Continuous coordinates: values in the original box; ordered discrete:
% grid index 1..m (uniform grid); categorical: labels k<i>_1..k<i>_m. The reference Pareto front of this
% instance and its status are in catalogue.csv, not here.
% Variables: x1:K x2:K x3:K x4:K x5:K x6:K x7:K x8:K
% Usage: PB = wfg9_k_8D(); F = PB.func_idx(PB.x0_idx);   % column vector of 3 objectives
%
lb = [0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0];
ub = [2.0 4.0 6.0 8.0 10.0 12.0 14.0 16.0];
tk = [NaN NaN NaN NaN 0.75 0.3333333333333333 0.6666666666666666 0.5833333333333334];   % knots of T: working value for continuous coordinates, canonical u for finite ones (NaN: affine)
tv = [NaN NaN NaN NaN 3.5 4.199999999999999 4.8999999999999995 5.6];   % their images
m = 13;
vt = {'K','K','K','K','K','K','K','K'};
E = cell(1, 8);
E{1} = [10.0 7.0 11.0 1.0 12.0 3.0 5.0 8.0 2.0 4.0 6.0 9.0 13.0];   % label j -> grid node
E{2} = [10.0 11.0 13.0 8.0 3.0 5.0 7.0 2.0 4.0 6.0 9.0 12.0 1.0];   % label j -> grid node
E{3} = [5.0 11.0 8.0 3.0 9.0 6.0 12.0 2.0 13.0 7.0 10.0 1.0 4.0];   % label j -> grid node
E{4} = [8.0 6.0 10.0 3.0 5.0 1.0 11.0 12.0 13.0 9.0 2.0 4.0 7.0];   % label j -> grid node
E{5} = [3.0 5.0 9.0 12.0 1.0 13.0 11.0 6.0 8.0 2.0 4.0 7.0 10.0];   % label j -> grid node
E{6} = [11.0 5.0 3.0 1.0 9.0 12.0 6.0 8.0 2.0 4.0 7.0 10.0 13.0];   % label j -> grid node
E{7} = [6.0 4.0 8.0 2.0 9.0 12.0 11.0 13.0 3.0 5.0 7.0 10.0 1.0];   % label j -> grid node
E{8} = [6.0 8.0 11.0 12.0 4.0 9.0 1.0 3.0 13.0 7.0 10.0 2.0 5.0];   % label j -> grid node
ProblemData = cell(1, 8);
ProblemData{1} = arrayfun(@(j) sprintf('k1_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{2} = arrayfun(@(j) sprintf('k2_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{3} = arrayfun(@(j) sprintf('k3_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{4} = arrayfun(@(j) sprintf('k4_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{5} = arrayfun(@(j) sprintf('k5_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{6} = arrayfun(@(j) sprintf('k6_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{7} = arrayfun(@(j) sprintf('k7_%d', j), (1:m)', 'UniformOutput', false);
ProblemData{8} = arrayfun(@(j) sprintf('k8_%d', j), (1:m)', 'UniformOutput', false);
PB.name = 'wfg9_k_8D';
PB.base_problem = 'WFG9';
PB.suite = 'MOO Benchmark Suite v2';
PB.nvar = 8;
PB.nobj = 3;
PB.var_types = vt;
PB.pattern = 'K';
PB.strategy = 'baseline';
PB.cardinality = [13 13 13 13 13 13 13 13];
PB.lb = lb(:); PB.ub = ub(:);
PB.m = m;
PB.ProblemData = ProblemData;
PB.x0_idx = [2.0 1.0 10.0 12.0 11.0 11.0 5.0 13.0];   % protocol starting point (Halton)
D = struct('name', 'wfg9_k_8D', 'n', 8, 'm', m, 'lb', lb(:), 'ub', ub(:), 'tk', tk(:), 'tv', tv(:));
D.vt = vt; D.E = E;
PB.func_idx = @(z) objective(z, D);
PB.decode = @(z) decode(z, D);
PB.idx2cell = @(z) idx2cell(z, D);
PB.cell2idx = @(xr) cell2idx(xr, D);
PB.func_F = @(xr) objective(cell2idx(xr, D), D);
end

function f = objective(z, D)
f = WFG9_orig(decode(z, D));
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
function f = WFG9_orig(z)
% WFG9 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example WFG9.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: z is a n-dimensional vector where n = k+l (k=4, l=4)
%
%   Problem characteristics:
%   n = 8 (k=4 position-related, l=4 distance-related); M = 3 objectives.
%   Variable z_i has bound [0, 2*i] (z_i in [0, zmax_i], zmax_i = 2*i).
%   Bounds: x1 in [0,2], x2 in [0,4], x3 in [0,6], x4 in [0,8], x5 in [0,10], x6 in [0,12], x7 in [0,14], x8 in [0,16]
%
%   Output: f is a M-dimensional vector (M=3) with the function values

% Parameters
M = 3;      % number of objectives
k = 4;      % number of position-related variables
l = 4;      % number of distance-related variables
n = k + l;  % total number of variables

% Parameters S
S = zeros(M, 1);
for m = 1:M
    S(m) = 2*m;
end

% Parameters A
A = ones(M-1, 1);

% Parameters zmax
zmax = zeros(n, 1);
for i = 1:n
    zmax(i) = 2*i;
end

% Transform z into [0,1] set
y = zeros(n, 1);
for i = 1:n
    y(i) = z(i)/zmax(i);
end

% First level mapping - Similar to WFG7, but applied to first n-1 variables
w = ones(n, 1);  % default weight
AA = 0.98/49.98;
BB = 0.02;
CC = 50;
r_sum = zeros(n-1, 1);

% Calculate r_sum (weighted sum of positions of subsequent variables)
for i = 1:n-1
    sum_numerator = 0;
    sum_denominator = 0;
    for j = i+1:n
        sum_numerator = sum_numerator + w(j)*y(j);
        sum_denominator = sum_denominator + w(j);
    end
    r_sum(i) = sum_numerator / sum_denominator;
end

% Calculate t1
t1 = zeros(n, 1);
for i = 1:n
    if i <= n-1
        t1(i) = y(i)^(BB + (CC-BB)*(AA - (1-2*r_sum(i))*abs(floor(0.5-r_sum(i))+AA)));
    else
        t1(i) = y(i);
    end
end

% Second level mapping - Combines elements from WFG5 (for k) and WFG4 (for l)
AAA = 0.35;
BBB = 0.001;
CCC = 0.05;
AAAA = 30;
BBBB = 95;
CCCC = 0.35;
t2 = zeros(n, 1);

for i = 1:n
    if i <= k
        % For positional variables: deception function (like WFG5)
        t2(i) = 1 + (abs(t1(i)-AAA)-BBB) * ((floor(t1(i)-AAA+BBB)*(1-CCC+(AAA-BBB)/BBB))/(AAA-BBB) + (floor(AAA+BBB-t1(i))*(1-CCC+(1-AAA-BBB)/BBB))/(1-AAA-BBB) + 1/BBB);
    else
        % For distance variables: multimodal function (like WFG4)
        t2(i) = (1 + cos((4*AAAA+2)*pi*(0.5-abs(t1(i)-CCCC)/(2*(floor(CCCC-t1(i))+CCCC)))) + 4*BBBB*(abs(t1(i)-CCCC)/(2*(floor(CCCC-t1(i))+CCCC)))^2) / (BBBB+2);
    end
end

% Third level mapping - Based on WFG6
t3 = zeros(M, 1);

for i = 1:M
    if i <= M-1
        % For position-related variables
        k_per_group = k/(M-1);
        start_idx = floor((i-1)*k_per_group) + 1;
        end_idx = floor(i*k_per_group);
        num_vars = end_idx - start_idx + 1;
        
        sum_val = 0;
        for ii = start_idx:end_idx
            inner_sum = 0;
            for jj = 0:(k_per_group-2)
                % Index calculation with modulo for cyclic pairs
                idx1 = ii;
                idx2 = start_idx + mod(ii + jj - start_idx + 1, num_vars);   % AMPL/WFG r_nonsep: next element cyclically (MOO v1 compared each element with itself)
                inner_sum = inner_sum + abs(t2(idx1) - t2(idx2));
            end
            sum_val = sum_val + (t2(ii) + inner_sum);
        end
        
        divisor = (num_vars / k_per_group) * ceil(k_per_group/2) * (1 + 2*k_per_group - 2*ceil(k_per_group/2));
        t3(i) = sum_val / divisor;
    else
        % For distance-related variables
        sum_val = 0;
        for ii = k+1:n
            inner_sum = 0;
            for jj = 0:(l-2)
                % Index calculation with modulo for cyclic pairs
                idx1 = ii;
                idx2 = k + 1 + mod(ii + jj - (k+1) + 1, n-k);   % AMPL/WFG r_nonsep (MOO v1: shifted index)
                inner_sum = inner_sum + abs(t2(idx1) - t2(idx2));
            end
            sum_val = sum_val + (t2(ii) + inner_sum);
        end
        
        divisor = ((n-k) / l) * ceil(l/2) * (1 + 2*l - 2*ceil(l/2));
        t3(i) = sum_val / divisor;
    end
end

% Define objective function variables
x = zeros(M, 1);
for i = 1:M
    if i <= M-1
        x(i) = max(t3(M), A(i))*(t3(i)-0.5)+0.5;
    else
        x(i) = t3(M);
    end
end

% Define objective function h
h = zeros(M, 1);

% Compute h[1]
h(1) = 1.0;
for i = 1:M-1
    h(1) = h(1) * sin(x(i)*pi/2);
end

% Compute h[m] for m = 2,...,M-1
for m = 2:M-1
    h(m) = 1.0;
    for i = 1:M-m
        h(m) = h(m) * sin(x(i)*pi/2);
    end
    h(m) = h(m) * cos(x(M-m+1)*pi/2);
end

% Compute h[M]
h(M) = cos(x(1)*pi/2);

% The objective functions
f = zeros(M, 1);
for m = 1:M
    f(m) = x(M) + S(m)*h(m);
end

end
