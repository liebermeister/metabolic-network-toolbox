function result = tree_colors(paths, options, given_colors)

% result = tree_colors(paths, options, given_colors)
%
% Colors for the nodes of a tree ("nametone" tree colors; e.g. protein categories and proteins in a proteomap, or pathways
% and metabolites): branches get clearly different colors, sub-branches inherit the color tone of
% their parent branch and differ a bit from it and from each other.
%
% Formula (see README.md in this folder), with color coordinates (hue, x2, x3) = (hue, s, v) for
% color_space 'hsv' and (hue, c, l) for 'oklch':
%   * own color of a node: string_color of its name
%   * top-level nodes (depth 1): given color (given_colors), otherwise their own color
%   * node at depth d >= 2, with parent color (H, X2, X3) and own color (hue, x2, x3):
%       [w_hue, w_2, w_3] = mix_weights * mix_decay^(d-2)
%       dh   = mod(hue - H + 0.5, 1) - 0.5        (shortest way around the hue circle)
%       hue' = mod(H + w_hue * dh, 1)
%       x2'  = X2 + w_2 * (x2 - X2)
%       x3'  = X3 + w_3 * (x3 - X3)
%   * nodes listed in given_colors (any depth) get the given color instead
%   The color of a node depends only on its path (names of the node and its ancestors) and on the
%   settings, not on the other nodes of the tree.
%
% Input:
%   paths         leaves of the tree, as a cell array; each leaf given by its path from the top level,
%                 either as a cell array of node names {'Metabolism', 'Glycolysis', 'pgk'} or as a
%                 string 'Metabolism/Glycolysis/pgk'
%   options       preset name ('map' (default), 'line' or 'bright') or struct with fields (missing
%                 fields are taken from the preset 'map'; see string_color_options):
%     color_space   'hsv' (default) or 'oklch' (perceptual color space)
%     hue_offset    hue of u1 = 0, as a fraction of the hue circle (default 0)
%     hue_range     width of the hue range, as a fraction of the hue circle (default 1: all hues)
%     s_min, s_max  saturation range of the own colors (HSV; between 0 and 1)
%     v_min, v_max  value (brightness) range of the own colors (HSV; between 0 and 1)
%     c_min, c_max  chroma range of the own colors (OKLCh; 0 = grey, up to about 0.37)
%     l_min, l_max  lightness range of the own colors (OKLCh; between 0 and 1)
%     brightness_levels  0 (default): continuous v (or l) of the own colors; n >= 2: n equally spaced
%                   levels (see string_color)
%     (min_distance and max_retries are ignored here: the color of a node depends only on its path)
%     mix_weights   [w_hue, w_2, w_3] for the first level below the top level (default [0.15 0.6 0.6]):
%                   how far a node moves from its parent's color towards its own color (0 = parent
%                   color, 1 = own color); a small w_hue keeps the hue of the parent
%     mix_decay     factor by which the weights decrease with each further level (default 0.6)
%     separator     separator in paths given as strings (default '/')
%   given_colors  (optional) predefined colors: n x 2 cell array {name, color}, where name is a node name
%                 or a full path 'A/B' and color is an RGB triple [r g b] or a hex code '#rrggbb';
%                 or the name of a table file (two tab-separated columns: name, hex code; lines
%                 starting with '%' or '!' are ignored)
%
% Output: struct result with fields
%   leaf_rgb, leaf_coords, leaf_hex   colors of the leaves (in the order of paths)
%   nodes      full paths of all nodes (column cell array, separator '/')
%   names      node names
%   depth      depth of each node (top level = 1)
%   parent     index of the parent node (0 for top-level nodes)
%   rgb, coords, hex                  colors of all nodes (coords: [hue, s, v] or [hue, c, l])
%   color_space                       'hsv' or 'oklch'
%
% Example:
%   paths = {'Metabolism/Glycolysis/pgk', 'Metabolism/Glycolysis/pyk', 'Translation/Ribosome/rplA'};
%   r = tree_colors(paths, 'map', {'Metabolism', [0.3 0.6 1]});
%
% See also string_color, string_color_options, coords_to_rgb

if ~exist('options', 'var') || isempty(options), options = 'map'; end
if ~exist('given_colors', 'var'), given_colors = {}; end
separator = '/';
if isstruct(options) && isfield(options, 'separator')
  separator = options.separator; options = rmfield(options, 'separator');
end
if ischar(options), options = string_color_options(options); end
if ~isfield(options, 'mix_decay') || ~isfield(options, 'l_min') || ~isfield(options, 'min_distance')
  options = string_color_options('map', options);
end
options.min_distance = 0;

% --- given colors -> color coordinates
given_names = {}; given_rgb = zeros(0, 3);
if ischar(given_colors)
  given_colors = read_color_table(given_colors);
end
for it = 1:size(given_colors, 1)
  col = given_colors{it, 2};
  if ischar(col)
    col = sscanf(col(2:end), '%2x')' / 255;
  end
  given_names{end+1, 1} = strrep(given_colors{it, 1}, separator, '/');
  given_rgb(end+1, :)   = col(:)';
end
switch options.color_space
  case 'hsv',   given_coords = rgb2hsv(given_rgb);
  case 'oklch', given_coords = rgb_to_oklch(given_rgb);
end

% --- nodes of the tree
nodes = {}; names = {}; depth = []; parent = []; leaf_index = zeros(numel(paths), 1);
for it = 1:numel(paths)
  p = paths{it};
  if ischar(p), p = strsplit(p, separator); end
  for d = 1:length(p)
    node = strjoin(p(1:d), '/');
    k = find(strcmp(node, nodes), 1);
    if isempty(k)
      nodes{end+1, 1} = node; names{end+1, 1} = p{d}; depth(end+1, 1) = d;
      if d == 1, parent(end+1, 1) = 0; else, parent(end+1, 1) = find(strcmp(strjoin(p(1:d-1), '/'), nodes), 1); end
      k = length(nodes);
    end
  end
  leaf_index(it) = k;
end

% --- colors (nodes are ordered such that parents come before their children)
[~, own] = string_color(names, options);
coords = zeros(length(nodes), 3);
for k = 1:length(nodes)
  ig = find(strcmp(nodes{k}, given_names), 1);
  if isempty(ig), ig = find(strcmp(names{k}, given_names), 1); end
  if ~isempty(ig)
    coords(k, :) = given_coords(ig, :);
  elseif depth(k) == 1
    coords(k, :) = own(k, :);
  else
    P  = coords(parent(k), :);
    w  = options.mix_weights * options.mix_decay^(depth(k) - 2);
    dh = mod(own(k, 1) - P(1) + 0.5, 1) - 0.5;
    coords(k, :) = [mod(P(1) + w(1) * dh, 1), P(2:3) + w(2:3) .* (own(k, 2:3) - P(2:3))];
  end
end
switch options.color_space
  case 'hsv',   rgb = hsv2rgb(coords);
  case 'oklch', [rgb, coords] = oklch_to_rgb(coords);
end

result.nodes  = nodes;
result.names  = names;
result.depth  = depth;
result.parent = parent;
result.coords = coords;
result.rgb    = rgb;
result.hex    = rgb_to_hex(rgb);
result.color_space = options.color_space;
result.leaf_coords = coords(leaf_index, :);
result.leaf_rgb    = rgb(leaf_index, :);
result.leaf_hex    = result.hex(leaf_index);


% ------------------------------------------------------------

function given_colors = read_color_table(filename)

given_colors = cell(0, 2);
lines = strsplit(fileread(filename), {'\r\n', '\n'});
for it = 1:length(lines)
  l = lines{it};
  if isempty(strtrim(l)) || l(1) == '%' || l(1) == '!', continue; end
  c = strsplit(l, '\t');
  if length(c) >= 2, given_colors(end+1, :) = {strtrim(c{1}), strtrim(c{2})}; end
end
