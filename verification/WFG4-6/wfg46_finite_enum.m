function wfg46_finite_enum(root, inst, out)
% Independent check of a finite WFG4/5/6 instance through the PUBLIC wrapper only.
%  A. reduction: for three position vectors p, all m^4 distance label vectors d are evaluated. With d* the minimiser of
%     f3, F(p, d) - F(p, d*) must be c(d) (1, 1, 1) with c(d) > 0 for every d ~= d* and c(d) independent of p
%     (f = g(d) + S h(x(p))): every point off d* is strictly dominated by the point with the same positions and d*.
%  B. all m^4 position label vectors at d* are evaluated and written to out (CSV) for the brute-force filter.
folders = {'D', 'K', 'DK'};
for k = 1:3, addpath(fullfile(root, 'core', folders{k})); end
PB = feval(inst); m = PB.m;
P0 = [1 1 1 1; m m m m; 1 m 2 m-1];
C = {}; dstar = [];
for ip = 1:3
  vals = zeros(m^4, 3); reps = zeros(m^4, 4); r = 0;
  for a = 1:m, for b = 1:m, for c = 1:m, for d = 1:m
    r = r + 1; z = [P0(ip, :) a b c d]; vals(r, :) = PB.func_idx(z)'; reps(r, :) = [a b c d];
  end, end, end, end
  [~, i0] = min(vals(:, 3));
  if ip == 1, dstar = reps(i0, :); elseif any(reps(i0, :) ~= dstar), error('d* depends on the positions'); end
  D = vals - vals(i0, :);
  if max(max(abs(D - D(:, 1)))) > 1e-12, error('F(p,d) - F(p,d*) is not a multiple of (1,1,1)'); end
  c = D(:, 1); c(i0) = [];
  if any(c <= 1e-12), error('a distance vector other than d* is not strictly dominated'); end
  C{ip} = D(:, 1);
end
if max(abs(C{1} - C{2})) > 1e-12 || max(abs(C{1} - C{3})) > 1e-12, error('g(d) depends on the positions'); end
fid = fopen(out, 'w'); n = 0;
for a = 1:m, for b = 1:m, for c = 1:m, for d = 1:m
  F = PB.func_idx([a b c d dstar]); fprintf(fid, '%.17g,%.17g,%.17g\n', F(1), F(2), F(3)); n = n + 1;
end, end, end, end
fclose(fid);
fprintf('%s: m = %d; reduction verified over %d distance vectors x 3 position vectors (min c = %.3g); %d position vectors at d* written\n', ...
        inst, m, m^4, min(min(C{1}(C{1} > 0))), n);
end
