function f = rate_constant_unit_in_per_s(unit, context)

% f = rate_constant_unit_in_per_s(unit, context)
%
% Conversion factor from a first-order rate constant unit (e.g. of kcat values) to 1/s
% (value in 1/s = f * value in 'unit')
%
% unit:    '1/s', 's^-1', '1/min', 'min^-1', '1/h', 'h^-1' (spaces ignored)
% context: optional text for error messages
%
% Unknown units give an error. Matlab functions in MNT use 1/s for kcat values. (since 2026-11-28)
% See also concentration_unit_in_mM, flux_unit_in_mM_per_s, energy_unit_in_kJ_per_mol, mass_unit_in_Da

eval(default('context', ''''''));

switch strrep(char(unit), ' ', '')
  case {'1/s', 's^-1', 's^{-1}', '1/sec', 'per_second'}, f = 1;
  case {'1/min', 'min^-1', 'min^{-1}'},                  f = 1/60;
  case {'1/h', 'h^-1', 'h^{-1}', '1/hour'},              f = 1/3600;
  otherwise
    if ~isempty(context), context = [' (' context ')']; end
    error('Unknown rate constant unit ''%s''%s; allowed: 1/s, 1/min, 1/h', char(unit), context);
end
