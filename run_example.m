function run_example(inst)
%RUN_EXAMPLE  Minimal use of the MOO Benchmark Suite v2 (MATLAB or Octave).
%   run_example                 runs the default instance dtlz2_cd_12D
%   run_example('wfg9_k_8D')    any instance of catalogue.csv
%
% Fixed protocol of this example (change it only explicitly in your own study):
%   start      PB.x0_idx (the protocol starting point stored in every wrapper)
%   budget     100*(n + 1) objective evaluations
%   solver     uniform random search on the admissible set (illustration only)
%   reference  the indicator reference of the catalogue (column indicator_reference) when there is one, otherwise the reference front
%   normalise  f_hat = (f - z_ideal) ./ (z_nadir - z_ideal), ideal and nadir of the true front (columns front_ideal
%              and front_nadir); in the section complementary_numerical, minimum and maximum of the reference
%   indicators IGD+ to that reference (main section only) and exact hypervolume of the normalised nondominated
%              points with reference point 1.1*ones(1, nobj), any number of objectives; points beyond it do not
%              contribute; main section only: its ratio to the hypervolume of the true front (column front_hypervolume)
% The 10 references of the section complementary_numerical are provisional: do not use them as true fronts
% (IGD, IGD+, hypervolume gap); the hypervolume of a solver's own points with a fixed reference point is fine.
if nargin < 1, inst = 'dtlz2_cd_12D'; end
here = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(here, 'core')));
row = catalogue_row(fullfile(here, 'catalogue.csv'), inst);
PB = feval(inst);
n = PB.nvar; budget = 100 * (n + 1);

% --- solver: random search from the protocol starting point
rand('seed', 1); %#ok<RAND>   reproducible in MATLAB and Octave
Z = zeros(budget, n); F = zeros(budget, PB.nobj);
Z(1, :) = PB.x0_idx;
for k = 1:budget
    if k > 1
        for i = 1:n
            if strcmp(PB.var_types{i}, 'C'), Z(k, i) = PB.lb(i) + rand * (PB.ub(i) - PB.lb(i));
            else, Z(k, i) = randi_(PB.cardinality(i)); end
        end
    end
    F(k, :) = PB.func_idx(Z(k, :))';
end
A = F(nondominated(F), :);

% --- reference front, normalisation and indicators
ref = row.reference_front;
if isfield(row, 'indicator_reference') && ~isempty(row.indicator_reference), ref = row.indicator_reference; end
R = csvread(fullfile(here, ref));
zi = min(R, [], 1); zn = max(R, [], 1);
if ~isempty(row.front_ideal), zi = sscanf(row.front_ideal, '%f')'; zn = sscanf(row.front_nadir, '%f')'; end
sc = max(zn - zi, eps);
An = (A - zi) ./ sc; Rn = (R - zi) ./ sc;
fprintf('%s: n = %d, %d objectives, types %s; %s, %s (%s)\n', inst, n, PB.nobj, row.types, row.collection_section, ...
        row.certification_class, row.certificate_type);
if ~isempty(row.reference_warning), fprintf('  warning: %s\n', row.reference_warning); end
fprintf('  budget %d evaluations, %d nondominated points\n', budget, size(A, 1));
H = hv(An, 1.1 * ones(1, PB.nobj));
fprintf('  hypervolume (normalised, reference point 1.1): %.6f\n', H);
if strcmp(row.collection_section, 'main')
    fprintf('  ratio to the hypervolume of the true front (%s): %.6f\n', row.front_hypervolume, H/str2double(row.front_hypervolume));
    fprintf('  IGD+ to %s (%d points): %.6f\n', ref, size(R, 1), igdplus(An, Rn));
else
    fprintf('  IGD+ not reported: the reference of this instance is provisional\n');
end
end

function k = randi_(m)
k = min(floor(rand * m) + 1, m);
end

function keep = nondominated(F)
N = size(F, 1); keep = true(N, 1);
for i = 1:N
    d = all(bsxfun(@le, F, F(i, :)), 2) & any(bsxfun(@lt, F, F(i, :)), 2);
    keep(i) = ~any(d);
end
end

function v = igdplus(A, R)
% IGD+ (Ishibuchi et al. 2015): mean over R of min over A of || max(a - r, 0) ||
d = zeros(size(R, 1), 1);
for j = 1:size(R, 1)
    D = max(bsxfun(@minus, A, R(j, :)), 0); d(j) = min(sqrt(sum(D .^ 2, 2)));
end
v = mean(d);
end

function v = hv(A, r)
% exact hypervolume (minimisation) of the points of A that strictly dominate r, any number of objectives:
% slices along the last objective, recursion on the nondominated part of each slice. Exact; fast enough for the
% archives of this example (seconds for about 100 nondominated points with 5 objectives)
A = A(all(bsxfun(@lt, A, r), 2), :);
if isempty(A), v = 0; return; end
A = unique(A, 'rows'); A = A(nondominated(A), :);
d = size(A, 2);
if d == 1, v = r - min(A); return; end
if d == 2
    A = sortrows(A, 1); v = 0; y = r(2);
    for i = 1:size(A, 1)
        if A(i, 2) < y, v = v + (r(1) - A(i, 1)) * (y - A(i, 2)); y = A(i, 2); end
    end
    return
end
A = sortrows(A, d); z = [A(:, d); r(d)]; v = 0;
for i = 1:size(A, 1)
    if z(i + 1) > z(i), v = v + hv(A(1:i, 1:d-1), r(1:d-1)) * (z(i + 1) - z(i)); end
end
end

function row = catalogue_row(file, inst)
fid = fopen(file, 'r'); head = strsplit(fgetl(fid), ','); row = [];
while true
    l = fgetl(fid); if ~ischar(l), break; end
    if strncmp(l, [inst ','], numel(inst) + 1)
        c = csvsplit(l); row = cell2struct(c(:), head(:), 1); break;
    end
end
fclose(fid);
if isempty(row), error('run_example: %s is not in the catalogue', inst); end
end

function c = csvsplit(l)
% split one CSV line, honouring double-quoted fields
c = {}; f = ''; q = false; i = 1;
while i <= numel(l)
    ch = l(i);
    if q
        if ch == '"' && i < numel(l) && l(i + 1) == '"', f(end + 1) = '"'; i = i + 1;
        elseif ch == '"', q = false;
        else, f(end + 1) = ch; end
    elseif ch == '"', q = true;
    elseif ch == ',', c{end + 1} = f; f = '';
    else, f(end + 1) = ch; end
    i = i + 1;
end
c{end + 1} = f;
end
