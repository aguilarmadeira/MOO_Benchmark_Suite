function wfg9_finite_export(root, inst, outdir)
% Public-wrapper export for the independent check of a finite WFG9 instance (D, K, DK).
%  nodes: the normalised value y_i = x_i / ub_i of every label j = 1..m of every coordinate (decoded by the wrapper);
%  sample: 2000 Halton decision vectors (labels) and their F, to check the formula used by the Python verifier;
%  sigma test: for 200 pairs of distance label vectors with equal sigma (found from the decoded nodes) and random
%  positions, F(p, d) - F(p, d') must be (g - g')(1, 1, 1) (the sigma reduction), checked here with g from F.
folders = {'D', 'K', 'DK'};
for k = 1:3, addpath(fullfile(root, 'core', folders{k})); end
PB = feval(inst); m = PB.m; n = 8;
Y = zeros(n, m);
for i = 1:n
  for j = 1:m
    z = ones(1, n); z(i) = j; x = PB.decode(z); Y(i, j) = x(i) / PB.ub(i);
  end
end
dlmwrite(fullfile(outdir, [inst '_nodes.csv']), Y, 'precision', 17);
pr = [2 3 5 7 11 13 17 19]; S = zeros(2000, n + 3);
for r = 1:2000
  z = zeros(1, n);
  for i = 1:n, z(i) = 1 + min(floor(vdc_(5000 + r, pr(i)) * m), m - 1); end
  S(r, :) = [z PB.func_idx(z)'];
end
dlmwrite(fullfile(outdir, [inst '_sample.csv']), S, 'precision', 17);
% sigma reduction through the wrapper
D = zeros(m^4, 4); sig = zeros(m^4, 1); r = 0;
for a = 1:m, for b = 1:m, for c = 1:m, for d = 1:m
  r = r + 1; D(r, :) = [a b c d]; sig(r) = Y(5, a) + Y(6, b) + Y(7, c) + Y(8, d);
end, end, end, end
[ss, o] = sort(sig); same = find(abs(diff(ss)) < 1e-14); worst = 0; npair = 0;
for q = 1:min(200, numel(same))
  k = same(1 + floor((q - 1) * numel(same) / 200));
  d1 = D(o(k), :); d2 = D(o(k + 1), :);
  p = 1 + mod([3 7 11 5] * q, m);
  F1 = PB.func_idx([p d1]); F2 = PB.func_idx([p d2]);
  dd = F1 - F2; worst = max(worst, max(abs(dd - dd(1)))); npair = npair + 1;
end
fprintf('%s: nodes and 2000 sample vectors written; sigma reduction: %d pairs with equal sigma, max |F1 - F2 - c (1,1,1)| = %.2e\n', inst, npair, worst);
if worst > 1e-12, error('sigma reduction violated'); end
end

function r = vdc_(k, b)
r = 0; f = 1;
while k > 0, f = f / b; r = r + f * mod(k, b); k = floor(k / b); end
end
