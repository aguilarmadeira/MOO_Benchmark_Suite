function build_indicator(root, inst, outfile)
%BUILD_INDICATOR  Indicator reference of a DTLZ4 or DTLZ4n2 instance with continuous position variables (2.0.1).
%   build_indicator(root, 'dtlz4_c_12D', 'out.csv')   root: the folder of the suite
%
% Indicator reference for a DTLZ4 / DTLZ4n2 instance with continuous position variables.
% On g = 0 every vector satisfies sum f^2 = 1, and such vectors are mutually nondominated, so every point of
% {positions admissible, distance variables at x = 0.5} is on the front. Continuous positions are sampled
% uniformly in angle (arc length / area), finite positions take every level; distance variables are set to the
% level or value that the wrapper decodes to exactly 0.5. Every vector is evaluated by the public wrapper.
% Spacing: pi/100 on the sphere octant (two continuous positions), pi/400 along curves (one continuous position).
% The result keeps the vectors that are distinct and nondominated in double precision.
addpath(genpath(fullfile(root, 'core')));
h_surface = pi/100; h_curve = pi/400;   % arc-length spacing on the unit sphere / circle
PB = feval(inst); n = PB.nvar; M = PB.nobj;
txt = fileread(which(inst));
tk = parsevec(txt, 'tk'); tv = parsevec(txt, 'tv');
z = PB.x0_idx;
for i = M:n                                   % distance variables -> x = 0.5 exactly
  if strcmp(PB.var_types{i}, 'C')
    if isnan(tk(i)), z(i) = 0.5; else, assert(tv(i) == 0.5); z(i) = tk(i); end
  else
    ok = false;
    for k = 1:PB.cardinality(i)
      zz = z; zz(i) = k; x = PB.decode(zz); if x(i) == 0.5, z(i) = k; ok = true; break; end
    end
    assert(ok, 'no level decodes to 0.5');
  end
end
x = PB.decode(z); assert(all(x(M:n) == 0.5));
P = cell(1, M - 1);                            % candidate z values per position variable
for i = 1:M-1
  if strcmp(PB.var_types{i}, 'C')
    assert(isnan(tk(i)) && PB.lb(i) == 0 && PB.ub(i) == 1, 'position T not affine identity');
    P{i} = 'C';
  else
    P{i} = 1:PB.cardinality(i);
  end
end
Z = [];
if M == 2
  h = h_curve; a = linspace(0, pi/2, round((pi/2)/h) + 1)';
  if ischar(P{1}), Z = [(2*a/pi).^(1/100)];
  else, Z = P{1}(:); end
  Z = [Z, repmat(z(2:end), size(Z, 1), 1)];
else   % M == 3: f = (cos A cos B, cos A sin B, sin A), A from x1, B from x2
  if ischar(P{2}), h = h_surface; else, h = h_curve; end
  nA = round((pi/2)/h) + 1; A = linspace(0, pi/2, nA)';
  if ischar(P{1}) && ischar(P{2})
    for j = 1:nA                                % rings of constant A, spacing h along each ring
      nb = max(1, round(cos(A(j)) * (pi/2) / h)) + 1;
      B = linspace(0, pi/2, nb)';
      Z = [Z; repmat((2*A(j)/pi)^(1/100), nb, 1), (2*B/pi).^(1/100)];
    end
  elseif ischar(P{1})
    for k = P{2}, Z = [Z; (2*A/pi).^(1/100), repmat(k, nA, 1)]; end
  else
    error('finite x1 not handled');
  end
  Z = [Z, repmat(z(3:end), size(Z, 1), 1)];
end
F = zeros(size(Z, 1), M);
for k = 1:size(Z, 1), F(k, :) = PB.func_idx(Z(k, :))'; end
% nondominated in double, distinct
[F, iu] = unique(F, 'rows'); keep = true(size(F, 1), 1);
for k = 1:size(F, 1)
  d = all(bsxfun(@le, F, F(k, :)), 2) & any(bsxfun(@lt, F, F(k, :)), 2); keep(k) = ~any(d);
end
F = F(keep, :);
dlmwrite(outfile, F, 'precision', '%.17g');
fprintf('%s: %d candidates, %d nondominated distinct vectors, max |sum f^2 - 1| = %.2e\n', inst, size(Z, 1), size(F, 1), max(abs(sum(F.^2, 2) - 1)));
end
function v = parsevec(txt, name)
t = regexp(txt, ['\n' name ' = \[([^\]]*)\]'], 'tokens', 'once'); v = str2num(['[' t{1} ']']);
end
