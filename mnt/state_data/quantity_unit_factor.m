function f = quantity_unit_factor(unit, expected_unit, context)

% f = quantity_unit_factor(unit, expected_unit, context)
%
% Conversion factor from 'unit' to 'expected_unit' (value in expected_unit = f * value in unit), for the units
% used in MNT: 'mM' (concentrations), 'mM/s' (fluxes), '1/s' (rate constants), 'kJ/mol' (energies), 'Da'
% (molecular masses), 'dimensionless'. Other expected units: 'unit' must be equal to 'expected_unit'
% (spaces ignored). Units that cannot be converted, and missing units (except for dimensionless quantities),
% give an error. (since 2026-11-28)
%
% See also concentration_unit_in_mM, flux_unit_in_mM_per_s, rate_constant_unit_in_per_s,
% energy_unit_in_kJ_per_mol, mass_unit_in_Da

eval(default('context', ''''''));
if ~isempty(context), ctx = [' (' context ')']; else, ctx = ''; end

unit = strrep(char(unit), ' ', '');
expected = strrep(char(expected_unit), ' ', '');
if isempty(unit)
  if strcmp(expected, 'dimensionless'), f = 1; return; end
  error('Missing unit%s; expected a unit convertible to %s', ctx, expected);
end
switch expected
  case 'mM',            f = concentration_unit_in_mM(unit, context);
  case 'mM/s',          f = flux_unit_in_mM_per_s(unit, context);
  case '1/s',           f = rate_constant_unit_in_per_s(unit, context);
  case 'kJ/mol',        f = energy_unit_in_kJ_per_mol(unit, context);
  case 'Da',            f = mass_unit_in_Da(unit, context);
  case 'dimensionless'
    if any(strcmp(unit, {'dimensionless', '1', '-'})), f = 1;
    else, error('Unit ''%s''%s: expected dimensionless', unit, ctx); end
  otherwise
    if strcmp(unit, expected), f = 1;
    else, error('Unit ''%s''%s does not match the expected unit ''%s''', unit, ctx, expected); end
end
