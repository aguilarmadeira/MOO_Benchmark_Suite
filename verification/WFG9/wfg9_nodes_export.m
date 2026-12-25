function wfg9_nodes_export(root, inst, outdir)
% Public-wrapper export of the decoded values y_i = x_i / ub_i of every label of the FINITE coordinates of a mixed
% WFG9 instance (rows of continuous coordinates are NaN). Used by wfg9_check_mixed.py.
d = dir(fullfile(root, 'core')); for k = 1:numel(d), if d(k).isdir && d(k).name(1) ~= '.', addpath(fullfile(root, 'core', d(k).name)); end, end
PB = feval(inst); m = PB.m; n = 8; Y = nan(n, m); z0 = PB.x0_idx(:)';
for i = 1:n
  if ~strcmp(PB.var_types{i}, 'C')
    for j = 1:m, z = z0; z(i) = j; x = PB.decode(z); Y(i, j) = x(i) / PB.ub(i); end
  end
end
dlmwrite(fullfile(outdir, [inst '_nodes.csv']), Y, 'precision', 17);
fprintf('%s: finite-coordinate nodes written\n', inst);
end
