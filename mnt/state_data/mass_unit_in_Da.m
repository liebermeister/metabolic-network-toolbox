function f = mass_unit_in_Da(unit, context)

% f = mass_unit_in_Da(unit, context)
%
% Conversion factor from a molecular mass unit to Da (= g/mol) (value in Da = f * value in 'unit')
%
% unit:    'Da', 'g/mol', 'kDa', 'kg/mol' (spaces ignored)
% context: optional text for error messages
%
% Unknown units give an error. Matlab functions in MNT use Da for molecular masses. (since 2026-11-28)
% See also concentration_unit_in_mM, rate_constant_unit_in_per_s

eval(default('context', ''''''));

switch strrep(char(unit), ' ', '')
  case {'Da', 'g/mol', 'dalton', 'Dalton'}, f = 1;
  case {'kDa', 'kg/mol'},                   f = 1000;
  otherwise
    if ~isempty(context), context = [' (' context ')']; end
    error('Unknown molecular mass unit ''%s''%s; allowed: Da, g/mol, kDa, kg/mol', char(unit), context);
end
