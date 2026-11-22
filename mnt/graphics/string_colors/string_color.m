function [rgb, coords, hex, h, keys] = string_color(strings, options)

% [rgb, coords, hex, h, keys] = string_color(strings, options)
%
% Color of a string (e.g. a metabolite, reaction or protein id), for display ("nametone" colors).
% The same string with the same settings always gives the same color (in Matlab and Python).
%
% Formula (see README.md in this folder):
%   1. h = string_hash(string)                         (integer between 0 and 2^32-1)
%   2. three numbers between 0 and 1 from the bits of h:
%        u1 = floor(h / 2^20) / 2^12                   (bits 21-32)
%        u2 = mod(floor(h / 2^10), 2^10) / 2^10        (bits 11-20)
%        u3 = mod(h, 2^10) / 2^10                      (bits 1-10)
%      optional (brightness_levels = n >= 2): u3 = floor(n * u3) / (n - 1)  (n equally spaced levels)
%   3. color coordinates (all between 0 and 1, except c):
%        hue = mod(hue_offset + hue_range * u1, 1)
%        color_space 'hsv':    s = s_min + (s_max - s_min) * u2,   v = v_min + (v_max - v_min) * u3
%        color_space 'oklch':  c = c_min + (c_max - c_min) * u2,   l = l_min + (l_max - l_min) * u3
%   4. RGB color: standard HSV -> RGB conversion, or OKLCh -> sRGB (oklch_to_rgb; colors outside the
%      screen's range get a lower chroma); hex code '#rrggbb' with each channel floor(255 * x + 0.5)
%   5. optional (min_distance > 0, for a list of strings): distinct strings are processed in sorted order
%      (by character codes); if the color of a string is closer than min_distance (Euclidean distance in
%      Oklab, see below) to the color of an earlier string, the string 'name#1', 'name#2', ... (up to
%      'name#<max_retries>') is used instead in steps 1-4, until the distance is large enough; if no try
%      is far enough, the try with the largest distance is used (the first one in case of ties).
%      Colors then depend on the list (only for strings whose color was too close to another one).
%      Oklab distance: between [l, c*cos(2 pi hue), c*sin(2 pi hue)] of the shown colors (rgb_to_oklch);
%      about 0.02 is just noticeable, 0.1 is clearly different (black - white: 1).
%
% To change a color afterwards while keeping its hue, change the second or third coordinate:
%   [~, x] = string_color('ATP');  x(3) = 0.5 * x(3);  rgb = coords_to_rgb(x, 'hsv');   % darker
%
% Input:
%   strings   string (char) or cell array of n strings
%   options   preset name ('line' (default), 'bright' or 'map'), or struct with fields (missing fields
%             are taken from the preset 'line'; see string_color_options):
%     color_space        'hsv' (default) or 'oklch' (perceptual color space)
%     hue_offset         hue of u1 = 0, as a fraction of the hue circle (default 0)
%     hue_range          width of the hue range, as a fraction of the hue circle (default 1: all hues)
%     s_min, s_max       saturation range (HSV; between 0 and 1)
%     v_min, v_max       value (brightness) range (HSV; between 0 and 1)
%     c_min, c_max       chroma range (OKLCh; 0 = grey, up to about 0.37)
%     l_min, l_max       lightness range (OKLCh; between 0 and 1)
%     brightness_levels  0 (default): continuous v (or l); n >= 2: n equally spaced levels between v_min
%                        and v_max (or l_min and l_max), so that colors of similar hue more often differ
%                        clearly in brightness (typical differences grow, but identical levels make near-identical pairs
%                        of similar hue more likely; against those, use min_distance)
%     min_distance       0 (default): off; > 0: minimal Oklab distance between the colors of different
%                        strings in the list (step 5; recommended: 0.05,
%                        which typically changes 1-2 colors of 12; with 0.1, about half of them)
%     max_retries        maximal number of tries 'name#k' in step 5 (default 20)
%     (mix_weights and mix_decay are used only by tree_colors)
%
% Output (one row per string):
%   rgb       n x 3 matrix of RGB values (between 0 and 1)
%   coords    n x 3 matrix of color coordinates: [hue, s, v] (HSV) or [hue, c, l] (OKLCh), as shown
%             (for OKLCh, c may be lower than computed in step 3, if the color was outside the screen range)
%   hex       cell array of hex codes '#rrggbb'
%   h         column vector of hash numbers (string_hash of the strings in keys)
%   keys      strings actually hashed (the input strings, or 'name#k' after step 5)
%
% Example:
%   ids = {'ATP', 'ADP', 'glucose'};
%   rgb = string_color(ids, 'bright');
%   plot(t, x(1,:), 'Color', rgb(1,:))
%
% See also string_hash, string_color_options, tree_colors, coords_to_rgb, oklch_to_rgb

if ~exist('options', 'var') || isempty(options), options = 'line'; end
if ischar(options), options = string_color_options(options); end
if ~isfield(options, 'mix_decay') || ~isfield(options, 'l_min') || ~isfield(options, 'min_distance')
  options = string_color_options('line', options);
end

if ischar(strings) || isstring(strings) && isscalar(strings), strings = {char(strings)}; end
strings = cellfun(@char, strings(:), 'UniformOutput', false);

if options.min_distance <= 0 || numel(strings) < 2
  keys = strings;
  [rgb, coords, h] = colors_of(keys, options);
else
  [unique_strings, ~, j] = unique(strings);          % sorted by character codes
  unique_keys = unique_strings;
  lab = zeros(0, 3);
  for it = 1:length(unique_strings)
    best_key = ''; best_d = -inf; best_lab = [];
    for k = 0:options.max_retries
      if k == 0, key = unique_strings{it}; else, key = sprintf('%s#%d', unique_strings{it}, k); end
      lab_k = oklab_of(colors_of({key}, options));
      if isempty(lab), d = inf; else, d = sqrt(min(sum((lab - lab_k).^2, 2))); end
      if d > best_d, best_key = key; best_d = d; best_lab = lab_k; end
      if d >= options.min_distance, break; end
    end
    unique_keys{it} = best_key;
    lab(end+1, :) = best_lab;
  end
  keys = unique_keys(j);
  [rgb, coords, h] = colors_of(keys, options);
end
hex = rgb_to_hex(rgb);


% ------------------------------------------------------------

function [rgb, coords, h] = colors_of(keys, options)

h = string_hash(keys);
u1 = floor(h / 2^20) / 2^12;
u2 = mod(floor(h / 2^10), 2^10) / 2^10;
u3 = mod(h, 2^10) / 2^10;
n = options.brightness_levels;
if n >= 2
  u3 = floor(n * u3) / (n - 1);
end
hue = mod(options.hue_offset + options.hue_range * u1, 1);
switch options.color_space
  case 'hsv'
    coords = [hue, options.s_min + (options.s_max - options.s_min) * u2, ...
                   options.v_min + (options.v_max - options.v_min) * u3];
    rgb = hsv2rgb(coords);
  case 'oklch'
    coords = [hue, options.c_min + (options.c_max - options.c_min) * u2, ...
                   options.l_min + (options.l_max - options.l_min) * u3];
    [rgb, coords] = oklch_to_rgb(coords);
end


function lab = oklab_of(rgb)

lch = rgb_to_oklch(rgb);
lab = [lch(:,3), lch(:,2) .* cos(2 * pi * lch(:,1)), lch(:,2) .* sin(2 * pi * lch(:,1))];
