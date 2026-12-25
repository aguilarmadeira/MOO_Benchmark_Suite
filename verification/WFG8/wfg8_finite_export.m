function wfg8_finite_export(root, inst, outdir)
% Public-wrapper export for the independent check of a finite WFG8 instance (D, K, DK).
%  nodes: normalised value y_i = x_i / ub_i of every label of every coordinate (decoded by the wrapper);
%  sample: 2000 Halton decision vectors (labels) and their F;
%  reduction test: for 200 random distance label vectors d and pairs of position label vectors p, p' with the same
%  position sum, g(p, d) = g(p', d), with g recovered as F - S h(x) (x from the decoded positions).
folders = {'D', 'K', 'DK'};
for k = 1:3, addpath(fullfile(root, 'core', folders{k})); end
PB = feval(inst); m = PB.m; n = 8; S = [2; 4; 6];
Y = zeros(n, m);
for i = 1:n
  for j = 1:m, z = ones(1, n); z(i) = j; x = PB.decode(z); Y(i, j) = x(i) / PB.ub(i); end
end
dlmwrite(fullfile(outdir, [inst '_nodes.csv']), Y, 'precision', 17);
pr = [2 3 5 7 11 13 17 19]; Smp = zeros(2000, n + 3);
for r = 1:2000
  z = zeros(1, n);
  for i = 1:n, z(i) = 1 + min(floor(vdc_(5000 + r, pr(i)) * m), m - 1); end
  Smp(r, :) = [z PB.func_idx(z)'];
end
dlmwrite(fullfile(outdir, [inst '_sample.csv']), Smp, 'precision', 17);
gof = @(z) g_of(PB, z, Y, S);
worst = 0;
for q = 1:200
  d = 1 + mod([3 5 7 11] * q + [1 2 3 4], m);
  p = 1 + mod([2 3 5 7] * q, m);
  % another position vector with the same position sum but a different x1 (so x differs and only g is compared)
  yp = [Y(1, p(1)) Y(2, p(2)) Y(3, p(3)) Y(4, p(4))]; best = [];
  for a = 1:m, for b = 1:m, for c = 1:m, for e = 1:m
    if isempty(best) && abs(Y(1, a) + Y(2, b) + Y(3, c) + Y(4, e) - sum(yp)) < 1e-15 && abs(Y(1, a) + Y(2, b) - yp(1) - yp(2)) > 1e-9
      best = [a b c e];
    end
  end, end, end, end
  if isempty(best), continue; end
  worst = max(worst, abs(gof([p d]) - gof([best d])));
end
fprintf('%s: nodes and 2000 sample vectors written; position-sum reduction: max |g(p,d) - g(p'',d)| = %.2e\n', inst, worst);
if worst > 1e-12, error('position-sum reduction violated'); end
end

function g = g_of(PB, z, Y, S)
F = PB.func_idx(z); y = zeros(1, 4);
for i = 1:4, y(i) = Y(i, z(i)); end
x1 = (y(1) + y(2)) / 2; x2 = (y(3) + y(4)) / 2;
h = [sin(pi * x1 / 2) * sin(pi * x2 / 2); sin(pi * x1 / 2) * cos(pi * x2 / 2); cos(pi * x1 / 2)];
gv = F - S .* h; g = gv(1);
if max(abs(gv - gv(1))) > 1e-12, error('F - S h(x) is not a multiple of (1,1,1)'); end
end

function r = vdc_(k, b)
r = 0; f = 1;
while k > 0, f = f / b; r = r + f * mod(k, b); k = floor(k / b); end
end
