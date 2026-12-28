function realise(root, inst, selected, outfile)
%REALISE  Evenly spread indicator reference: evaluates with the public wrapper the positions chosen by coverage.py (2.1.0).
%   realise(root, 'dtlz3_5_c_12D', 'selected.csv', 'out.csv')   selected.csv: written by "coverage.py select"
%
% The distance variables are at their optimum. A continuous position takes the value given, a discrete or categorical one the
% label with that value. In WFG1 (CD, CK) each position is a weighted mean of one continuous and one finite variable; the first
% level that realises it is used. The vectors that are distinct and nondominated in double precision are written.
addpath(genpath(fullfile(root, 'core'))); PB = feval(inst); n = PB.nvar; M = PB.nobj; m = PB.m; A = csvread(selected); U = A(:, 1:M-1);
C = strcmp(PB.var_types, 'C'); wfg = strncmp(inst, 'wfg1', 4); np = M - 1; if wfg, np = 4; end
z0 = ones(1, n); z0(C) = PB.lb(C); L = nan(n, m); if wfg, best = 0.35*2*(1:n); else, best = 0.5*ones(1, n); end
for i = find(~C(:)'), for k = 1:m, z = z0; z(i) = k; x = PB.decode(z); L(i, k) = x(i); end, end     % value of every label
txt = fileread(which(inst)); tk = vec_(txt, 'tk'); tv = vec_(txt, 'tv'); z = z0;
for i = np+1:n
  if C(i), assert(abs(tv(i) - best(i)) < 1e-12); z(i) = tk(i); else, [e, z(i)] = min(abs(L(i, :) - best(i))); assert(e < 1e-12); end
end
F = zeros(size(U, 1), M); e = 0;
for r = 1:size(U, 1)
  if ~wfg
    for i = 1:np, if C(i), z(i) = U(r, i); else, [d, z(i)] = min(abs(L(i, :) - U(r, i))); assert(d < 1e-9); end, end
  else
    for j = 1:2
      p = 2*j - 1; c = p + ~C(p); f = p + C(p); v = (L(f, :)/(2*f)).^0.02; w = (U(r, j)*(2*c + 2*f) - 2*f*v)/(2*c); [~, k] = max(w > -1e-9 & w < 1 + 1e-9); assert(abs(w(k) - 0.5) <= 0.5 + 1e-9);
      z(f) = k; z(c) = 2*c*min(max(w(k), 0), 1)^50;
    end
  end
  F(r, :) = PB.func_idx(z)'; e = max(e, max(abs(F(r, :) - A(r, M:end))));
end
F = unique(F, 'rows'); keep = true(size(F, 1), 1);
for k = 1:size(F, 1), b = bsxfun(@le, F, F(k, :)); b = all(b, 2); b(k) = false; keep(k) = ~any(b); end
F = F(keep, :); dlmwrite(outfile, F, 'precision', '%.17g');
fprintf('%s: %d positions, %d vectors written; largest difference to the formula %.1e\n', inst, size(U, 1), size(F, 1), e);
end
function v = vec_(txt, name)
t = regexp(txt, ['\n' name ' = \[([^\]]*)\]'], 'tokens', 'once'); v = str2num(['[' t{1} ']']);
end
