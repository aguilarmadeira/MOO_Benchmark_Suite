function wfg3_finite_enum(root, inst, out)
% Independent enumeration of the image of a finite WFG3 instance (D, K, DK) through the PUBLIC wrapper only.
% f depends on z only through x1(z1,z2), t(z3,z4) and g(z5..z8) (separate blocks; docs/FRONTS_AND_WFG_AUDIT.md).
%  A. positions fixed, all m^4 distance labels: g = f3 - min f3 (g = 0 is admissible), one realising label vector per g;
%  B. distances at a g = 0 vector, all m^2 labels of (z1,z2): x1 = f1;
%  C. distances at the largest g, all m^2 labels of (z3,z4): t from f1 = x1 + g(1 + x1(2t-1)) (x1 > 0 chosen);
%  D. every combination (x1, t, g) evaluated again through the wrapper with its realising labels -> out (CSV).
addpath(fullfile(root, 'core', 'D')); addpath(fullfile(root, 'core', 'K')); addpath(fullfile(root, 'core', 'DK'));
PB = feval(inst); m = PB.m;
z = ones(1, 8); vals = []; reps = [];
for a = 1:m, for b = 1:m, for c = 1:m, for d = 1:m
  z(5:8) = [a b c d]; F = PB.func_idx(z); vals(end+1) = F(3); reps(end+1, :) = [a b c d];
end, end, end, end
gall = vals - min(vals); [gk, ia] = uniquetol_(gall); G = gall(ia); GR = reps(ia, :);
[~, i0] = min(abs(G)); zg0 = GR(i0, :); [~, imax] = max(G); zgm = GR(imax, :);
X = []; XR = [];
for a = 1:m, for b = 1:m
  z = [a b 1 1 zg0]; F = PB.func_idx(z); X(end+1) = F(1); XR(end+1, :) = [a b];
end, end
[~, ia] = uniquetol_(X); X1 = X(ia); X1R = XR(ia, :);
[~, ix] = max(X1); xr = X1R(ix, :); xv = X1(ix); gv = G(imax);
T = []; TR = [];
for a = 1:m, for b = 1:m
  z = [xr a b zgm]; F = PB.func_idx(z); s = ((F(1) - xv) / gv - 1) / xv; T(end+1) = (s + 1) / 2; TR(end+1, :) = [a b];
end, end
[~, ia] = uniquetol_(T); TT = T(ia); TTR = TR(ia, :);
fid = fopen(out, 'w'); n = 0;
for i = 1:numel(X1), for j = 1:numel(TT), for k = 1:numel(G)
  z = [X1R(i, :) TTR(j, :) GR(k, :)]; F = PB.func_idx(z);
  fprintf(fid, '%.17g,%.17g,%.17g\n', F(1), F(2), F(3)); n = n + 1;
end, end, end
fclose(fid);
fprintf('%s: m = %d, |X1| = %d, |T| = %d, |G| = %d, %d candidate vectors evaluated by the wrapper\n', inst, m, numel(X1), numel(TT), numel(G), n);
end

function [u, ia] = uniquetol_(v)
% distinct values up to 1e-12 (absolute); ia: first index of each
[s, o] = sort(v(:)'); keep = [true, diff(s) > 1e-12]; ia = o(keep); u = s(keep);
end
