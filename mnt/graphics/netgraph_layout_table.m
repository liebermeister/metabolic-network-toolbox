function layout_table = netgraph_layout_table(networkG)

% NETGRAPH_LAYOUT_TABLE SBtab table with the layout of a network for graphics
%
% layout_table = netgraph_layout_table(networkG)
%
% SBtab table (TableID 'NetworkLayout', TableType 'Position') with the layout of networkG (network for
% graphics, e.g. from netgraph_make_layout_network), to be stored in an SBtab model file together with
% the full model (see mnt_save_model_and_state). Columns: !Element (metabolite or reaction ID, adjusted
% to SBML syntax as in network_to_sbtab), !Position:x, !Position:y, !IsFixed, !IsInvisible, and (if
% networkG.graphics_par contains layout_metcolors or layout_actcolors, see netgraph_read_positions;
% since 2026-11-23) !Color (hex code '#rrggbb', empty for elements without colour). Graphics options of the
% layout (networkG.graphics_par.layout_graphics_options, e.g. a smaller font size for a large network) are
% written as the table attribute GraphicsOptions (since 2026-11-30; see netgraph_layout_graphics_options).
% Only the elements of networkG are listed; metabolites and reactions of the full model that are not
% listed (e.g. cofactors) are not shown in network graphics.
%
% The TableID is 'NetworkLayout' (not 'Position'), so that sbtab_to_network does not apply the layout
% to the full network. The network for graphics is rebuilt by netgraph_layout_from_table.
%
% (Until 2026-11-17 the IMF function imf_layout_table.)
%
% See also: netgraph_layout_from_table, netgraph_print_positions

% element ids adjusted as in network_to_sbtab (option adjust_metabolite_ids, default), so that they
% match the ids in the SBtab model tables
[metabolites, actions] = network_adjust_names_for_sbml_export(networkG.metabolites, networkG.actions);
names = [column(metabolites); column(actions)];
x     = networkG.graphics_par.x;
fixed = zeros(length(names),1);
if isfield(networkG.graphics_par,'fixed') && numel(networkG.graphics_par.fixed) == length(names)
  fixed = column(networkG.graphics_par.fixed);
end
invisible = zeros(length(names),1);
if isfield(networkG.graphics_par,'metinvisible') && isfield(networkG.graphics_par,'actinvisible')
  invisible = [column(networkG.graphics_par.metinvisible); column(networkG.graphics_par.actinvisible)];
end

column_names  = {'Element','Position:x','Position:y','IsFixed','IsInvisible'};
column_values = {names, column(x(1,:)), column(x(2,:)), double(fixed(:) ~= 0), double(invisible(:) ~= 0)};

% colours (column !Color; since 2026-11-23)
nm = length(networkG.metabolites); nr = length(networkG.actions);
colors = nan(nm + nr, 3);
has_colors = 0;
if isfield(networkG.graphics_par,'layout_metcolors') && size(networkG.graphics_par.layout_metcolors,1) == nm
  colors(1:nm,:) = networkG.graphics_par.layout_metcolors; has_colors = 1;
end
if isfield(networkG.graphics_par,'layout_actcolors') && size(networkG.graphics_par.layout_actcolors,1) == nr
  colors(nm+1:end,:) = networkG.graphics_par.layout_actcolors; has_colors = 1;
end
if has_colors
  hex = repmat({''}, nm + nr, 1);
  ok  = all(isfinite(colors), 2);
  hex(ok) = rgb_to_hex(colors(ok,:));
  column_names{end+1}  = 'Color';
  column_values{end+1} = hex;
end

attributes = struct('TableID','NetworkLayout','TableType','Position', ...
                    'TableName','Network layout for graphics', 'Comment','Elements not listed are not shown');
% graphics options of the layout (attribute GraphicsOptions; since 2026-11-30; see netgraph_layout_graphics_options)
[~, graphics_options] = netgraph_layout_graphics_options(networkG);
fn = fieldnames(graphics_options);
if ~isempty(fn)
  parts = cellfun(@(f) sprintf('%s=%s', f, strtrim(sprintf('%.6g ', graphics_options.(f)))), fn, 'UniformOutput', false);
  attributes.GraphicsOptions = strjoin(parts', '; ');
end
layout_table = sbtab_table_construct(attributes, column_names, column_values);
