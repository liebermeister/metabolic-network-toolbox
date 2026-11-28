function f = sbtab_table_concentration_factor(sbtab_table, table_label)

% f = sbtab_table_concentration_factor(sbtab_table, table_label)
%
% Conversion factor from the concentration unit of an SBtab table to mM (values in mM = f * values in the table)
%
% The unit is taken from the table attribute Unit or, if missing, from the column Unit (all rows must have the
% same unit). If neither is given, mM is assumed (f = 1, with a warning). Unknown units, different units in one
% table and logarithmic values (Scale attribute or column) give an error. table_label (optional): name used in
% error messages.
%
% See also sbtab_table_unit_factor, concentration_unit_in_mM

eval(default('table_label', '''SBtab table'''));

f = sbtab_table_unit_factor(sbtab_table, 'mM', table_label);
