function f = energy_unit_in_kJ_per_mol(unit, context)

% f = energy_unit_in_kJ_per_mol(unit, context)
%
% Conversion factor from a molar energy unit to kJ/mol (value in kJ/mol = f * value in 'unit'),
% e.g. for Gibbs free energies of reaction and chemical potentials
%
% unit:    'kJ/mol', 'J/mol', 'kcal/mol', 'cal/mol' (spaces ignored; also written as kJ*mol^-1 etc)
% context: optional text for error messages (e.g. file name and quantity)
%
% Unknown units give an error. Matlab functions in MNT use kJ/mol for energies. (since 2026-11-28)
% See also concentration_unit_in_mM, flux_unit_in_mM_per_s

eval(default('context', ''''''));

u = strrep(strrep(strrep(char(unit), ' ', ''), '*mol^-1', '/mol'), 'mol^-1', '/mol');
switch u
  case {'kJ/mol'},   f = 1;
  case {'J/mol'},    f = 0.001;
  case {'kcal/mol'}, f = 4.184;
  case {'cal/mol'},  f = 0.004184;
  otherwise
    if ~isempty(context), context = [' (' context ')']; end
    error('Unknown energy unit ''%s''%s; allowed: kJ/mol, J/mol, kcal/mol, cal/mol', char(unit), context);
end
