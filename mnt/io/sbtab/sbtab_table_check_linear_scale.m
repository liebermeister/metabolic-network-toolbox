function sbtab_table_check_linear_scale(sbtab_table, table_label)

% sbtab_table_check_linear_scale(sbtab_table, table_label)
%
% Error if an SBtab table declares logarithmic values (table attribute Scale or column Scale, e.g. 'Log10', 'ln'),
% for readers that expect values on a linear scale. Allowed: no Scale, or Scale '', 'Lin', 'linear'.
% (since 2026-11-28; before, the Scale was not checked, so log values would have been read as linear values)

eval(default('table_label', '''SBtab table'''));
if isempty(sbtab_table), return; end

scales = {};
if isfield(sbtab_table, 'attributes') && isfield(sbtab_table.attributes, 'Scale')
  scales = {sbtab_table.attributes.Scale};
end
if sbtab_table_has_column(sbtab_table, 'Scale')
  scales = [scales; column(sbtab_table_get_column(sbtab_table, 'Scale'))];
end
scales = unique(lower(strtrim(scales)));
bad = setdiff(scales, {'', 'lin', 'linear'});
if length(bad)
  error('%s: values on a logarithmic scale (Scale=%s) are not supported here; please give linear values', table_label, strjoin(bad', ', '));
end
