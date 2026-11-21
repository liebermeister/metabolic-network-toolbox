function [ok, mismatch] = mnt_check_thermodynamic_data(N, data, tol)

% [ok, mismatch] = mnt_check_thermodynamic_data(N, data, tol)
%
% Check the relations between thermodynamic quantities (units kJ/mol and mM; standard concentration 1 mM):
%   keq vs dmu0:      dmu0 = - RT log(keq)
%   dmu0 vs mu0:      dmu0 = N' * mu0
%   dmu vs dmu0, c:   dmu  = dmu0 + RT N' log(c)   (dmu0 from data.dmu0, data.keq, or data.mu0)
%
% data: struct with optional fields keq, dmu0, mu0, dmu, c (vectors; NaN = unknown; dmu and c may have several
%       columns, one per state)
% mismatch: struct with a field for each relation that could be checked (differences in kJ/mol, NaN where values
%           are missing)
% tol: tolerance in kJ/mol (default: 10^-4)

eval(default('tol','[]'));
mismatch = struct;
ok = 1;
f = @(name) isfield(data, name) && ~isempty(data.(name));
dmu0 = [];
if f('keq') && f('dmu0')
  mismatch.keq_dmu0 = data.dmu0 + RT * log(data.keq);
end
if f('mu0') && f('dmu0')
  mismatch.dmu0_mu0 = data.dmu0 - N' * data.mu0;
end
if f('dmu0'),     dmu0 = data.dmu0;
elseif f('keq'),  dmu0 = -RT * log(data.keq);
elseif f('mu0'),  dmu0 = N' * data.mu0;
end
if f('dmu') && f('c') && ~isempty(dmu0)
  mismatch.dmu_dmu0_c = data.dmu - (repmat(dmu0, 1, size(data.c,2)) + RT * N' * log(data.c));
end
names = fieldnames(mismatch);
for it = 1:length(names)
  m = mismatch.(names{it});
  if isempty(tol), t = 10^-4; else, t = tol; end
  ok = ok && all(abs(m(isfinite(m))) <= t);
end
