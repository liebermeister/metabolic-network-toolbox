function [networkG, options] = netgraph_layout_graphics_options(networkG, options)

% NETGRAPH_LAYOUT_GRAPHICS_OPTIONS Graphics options that belong to a network layout (e.g. font size of a large network)
%
% networkG            = netgraph_layout_graphics_options(networkG, options)    set options
% [networkG, options] = netgraph_layout_graphics_options(networkG)             get options (struct, empty if none)
% options             = netgraph_layout_graphics_options(options_string)       parse an SBtab attribute value
%
% Some graphics options depend on the layout rather than on the figure, e.g. a smaller font size and smaller
% metabolite curves for a large, dense network. They are stored with the layout:
%   - in networkG.graphics_par.layout_graphics_options (struct; field names: options of netgraph_draw, e.g.
%     FontSize, metcurves_size, shade_long_lines), and also directly in networkG.graphics_par, so that
%     netgraph_draw uses them as default values (options given in a call to netgraph_draw or
%     netgraph_concentrations still override them);
%   - in SBtab files, as the attribute GraphicsOptions of the layout table (TableID 'NetworkLayout', written by
%     netgraph_layout_table, read by netgraph_layout_from_table), e.g.
%       GraphicsOptions='FontSize=4; metcurves_size=0.035 0.0175; shade_long_lines=0.2'
%     (numerical values only; vectors as numbers separated by spaces).
%
% (Since 2026-11-30.)
%
% See also: netgraph_layout_table, netgraph_layout_from_table, netgraph_draw

if ischar(networkG) || isstring(networkG)
  % parse an attribute string
  networkG = parse_options(char(networkG));
  return
end

if ~exist('options', 'var')
  options = struct;
  if isfield(networkG, 'graphics_par') && isfield(networkG.graphics_par, 'layout_graphics_options')
    options = networkG.graphics_par.layout_graphics_options;
  end
  return
end

if ischar(options) || isstring(options), options = parse_options(char(options)); end
if ~isstruct(options), error('options must be a struct or an attribute string'); end
fn = fieldnames(options);
for it = 1:length(fn)
  if ~isnumeric(options.(fn{it})), error('netgraph_layout_graphics_options: option %s must be numerical', fn{it}); end
  networkG.graphics_par.(fn{it}) = options.(fn{it});
end
networkG.graphics_par.layout_graphics_options = options;


% -------------------------------------------------------------------------------------------

function options = parse_options(str)

options = struct;
parts = strtrim(strsplit(str, ';'));
parts = parts(~cellfun(@isempty, parts));
for it = 1:length(parts)
  kv = strsplit(parts{it}, '=');
  if length(kv) ~= 2, error('netgraph_layout_graphics_options: cannot parse "%s"', parts{it}); end
  value = str2num(kv{2}); %#ok<ST2NM>
  if isempty(value), error('netgraph_layout_graphics_options: value of %s is not numerical', strtrim(kv{1})); end
  options.(strtrim(kv{1})) = value;
end
