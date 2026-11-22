function options = string_color_options(preset, options)

% options = string_color_options(preset, options)
%
% Settings for string_color and tree_colors ("nametone" colors). Users who choose the same settings get the same colors.
%
% Input:   preset   'line' (default), 'bright' or 'map' (see below)
%          options  (optional) struct with fields that override the preset
%
% Fields:
%   color_space  'hsv' (default) or 'oklch' (perceptual color space: equal steps in hue, chroma or
%                lightness look about equally large; see README.md)
%   hue_offset   hue of u1 = 0, as a fraction of the hue circle (between 0 and 1; in HSV, 0 = red,
%                1/3 = green, 2/3 = blue; in OKLCh, 0 = pink-red, about 0.4 = green, 0.7 = blue)
%   hue_range    width of the hue range, as a fraction of the hue circle (1: all hues; e.g. 0.2: only
%                hues between hue_offset and hue_offset + 0.2)
%   s_min, s_max range of the saturation (HSV; 0 = grey, 1 = full color)
%   v_min, v_max range of the value (HSV; brightness; 0 = black, 1 = bright)
%   c_min, c_max range of the chroma (OKLCh; 0 = grey, about 0.37 = the most intense colors of the
%                screen; colors outside the screen's range get a lower chroma, see oklch_to_rgb)
%   l_min, l_max range of the lightness (OKLCh; 0 = black, 1 = white)
%   brightness_levels  0 (default): continuous v (HSV) or l (OKLCh); n >= 2: n equally spaced levels
%                between v_min and v_max (or l_min and l_max), so that colors of similar hue more often
%                differ clearly in brightness (typical differences grow, but identical levels make
%                near-identical pairs of similar hue more likely; against those, use min_distance)
%   min_distance (string_color only) 0 (default): off; > 0: for a list of strings, colors closer than this
%                (Euclidean distance in Oklab; 0.02 just noticeable, 0.1 clearly different;
%                recommended: 0.05) to the color of
%                an earlier string (sorted order) are replaced by the color of 'name#1', 'name#2', ...
%                (see string_color); colors then depend on the list
%   max_retries  (string_color only) maximal number of tries 'name#k' for min_distance (default 20)
%   mix_weights  (tree_colors only) [w_hue, w_2, w_3]: how much a node of the tree deviates from its
%                parent's color towards its own (string) color, for the first level below the top
%                level; w_hue for the hue, w_2 for s (HSV) or c (OKLCh), w_3 for v (HSV) or l (OKLCh);
%                0 = parent color, 1 = own color
%   mix_decay    (tree_colors only) factor by which the mix_weights decrease with each further level
%
% Presets (ranges)
%                   HSV: s       v           OKLCh: c      l
%   'line'          0.55-1    0.45-0.8         0.10-0.20   0.45-0.65   lines and symbols on white
%                                                                      (rich, clearly darker than white)
%   'bright'        0.65-1    0.85-1           0.15-0.26   0.62-0.80   bright, saturated lines and symbols
%   'map'           0.3-0.6   0.8-0.95         0.07-0.14   0.74-0.88   areas (proteomaps, treemaps;
%                                                                      light, can carry black text)
%   All presets: color_space 'hsv', hue_offset 0, hue_range 1, brightness_levels 0, min_distance 0,
%   max_retries 20, mix_weights [0.15 0.6 0.6], mix_decay 0.6
%
% Examples:
%   options = string_color_options('line', struct('v_max', 0.6));            % darker line colors
%   options = string_color_options('bright', struct('color_space', 'oklch')); % perceptual, bright

if ~exist('preset', 'var') || isempty(preset), preset = 'line'; end
if ~exist('options', 'var') || isempty(options), options = struct; end

d = struct('color_space', 'hsv', 'hue_offset', 0, 'hue_range', 1);
switch preset
  case 'line'
    d.s_min = 0.55; d.s_max = 1;    d.v_min = 0.45; d.v_max = 0.8;
    d.c_min = 0.10; d.c_max = 0.20; d.l_min = 0.45; d.l_max = 0.65;
  case 'bright'
    d.s_min = 0.65; d.s_max = 1;    d.v_min = 0.85; d.v_max = 1;
    d.c_min = 0.15; d.c_max = 0.26; d.l_min = 0.62; d.l_max = 0.80;
  case 'map'
    d.s_min = 0.3;  d.s_max = 0.6;  d.v_min = 0.8;  d.v_max = 0.95;
    d.c_min = 0.07; d.c_max = 0.14; d.l_min = 0.74; d.l_max = 0.88;
  otherwise
    error('Unknown preset "%s" (use ''line'', ''bright'' or ''map'')', preset);
end
d.brightness_levels = 0;
d.min_distance = 0;
d.max_retries = 20;
d.mix_weights = [0.15 0.6 0.6];
d.mix_decay   = 0.6;

fn = fieldnames(options);
for it = 1:length(fn)
  if ~isfield(d, fn{it}), warning('string_color_options: unknown option "%s"', fn{it}); end
  d.(fn{it}) = options.(fn{it});
end
if ~any(strcmp(d.color_space, {'hsv', 'oklch'}))
  error('Unknown color space "%s" (use ''hsv'' or ''oklch'')', d.color_space);
end
options = d;
