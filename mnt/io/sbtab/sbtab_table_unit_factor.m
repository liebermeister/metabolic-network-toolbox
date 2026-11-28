function [f, unit] = sbtab_table_unit_factor(sbtab_table, expected_unit, table_label)

% [f, unit] = sbtab_table_unit_factor(sbtab_table, expected_unit, table_label)
%
% Conversion factor from the unit of an SBtab table to expected_unit (values in expected_unit = f * values in the
% table), for the units used in MNT ('mM', 'mM/s', '1/s', 'kJ/mol', 'Da', 'dimensionless'; see quantity_unit_factor)
%
% The unit is taken from the table attribute Unit or, if missing, from the column Unit (all rows must have the
% same unit). If neither is given, expected_unit is assumed (f = 1, with a warning; unit = ''). Units that cannot
% be converted, different units in one table, and logarithmic values (Scale) give an error.
% table_label (optional): name used in messages. (since 2026-11-28)
%
% See also sbtab_table_concentration_factor, quantity_unit_factor

eval(default('table_label', '''SBtab table'''));

f = 1; unit = '';
if isempty(sbtab_table), return; end
sbtab_table_check_linear_scale(sbtab_table, table_label);

attributes = sbtab_table.attributes;
if isfield(attributes, 'Unit') && ~isempty(attributes.Unit)
  unit = attributes.Unit;
elseif sbtab_table_has_column(sbtab_table, 'Unit')
  units = sbtab_table_get_column(sbtab_table, 'Unit');
  units = unique(units(~cellfun(@isempty, strtrim(units))));
  if length(units) > 1
    error('Different units in %s: %s', table_label, strjoin(column(units)', ', '));
  end
  if length(units), unit = units{1}; end
end

if ~isempty(unit)
  f = quantity_unit_factor(unit, expected_unit, table_label);
elseif ~strcmp(strrep(expected_unit, ' ', ''), 'dimensionless')
  warning('%s declares no unit; values are read as %s', table_label, expected_unit);
end
