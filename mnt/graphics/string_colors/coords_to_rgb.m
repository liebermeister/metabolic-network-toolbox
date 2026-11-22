function rgb = coords_to_rgb(coords, color_space)

% rgb = coords_to_rgb(coords, color_space)
%
% Convert color coordinates (second output of string_color, field coords of tree_colors) to RGB,
% e.g. after changing one of the three numbers.
%
% Input:   coords       n x 3 matrix: [hue, s, v] (color_space 'hsv') or [hue, c, l] (color_space 'oklch')
%          color_space  'hsv' (default) or 'oklch'; a struct of options (string_color_options) also works
% Output:  rgb          n x 3 matrix of sRGB values (between 0 and 1)
%
% Example:  [~, x] = string_color('ATP', 'line');  x(3) = 0.8 * x(3);  rgb = coords_to_rgb(x, 'hsv');

if ~exist('color_space', 'var') || isempty(color_space), color_space = 'hsv'; end
if isstruct(color_space), color_space = color_space.color_space; end
switch color_space
  case 'hsv',   rgb = hsv2rgb(coords);
  case 'oklch', rgb = oklch_to_rgb(coords);
  otherwise,    error('Unknown color space "%s"', color_space);
end
