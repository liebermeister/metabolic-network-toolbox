function rgb = hex_to_rgb(hex)

% rgb = hex_to_rgb(hex)
%
% RGB colors of hex color codes '#rrggbb' (inverse of rgb_to_hex; since 2026-11-23).
%
% Input:   hex   string or cell array of strings '#rrggbb' or 'rrggbb' (case-insensitive); empty or
%                invalid entries give NaN
% Output:  rgb   n x 3 matrix of RGB values (between 0 and 1)

if ischar(hex) || isstring(hex), hex = cellstr(hex); end
rgb = nan(numel(hex), 3);
for it = 1:numel(hex)
  h = strtrim(char(hex{it}));
  if startsWith(h, '#'), h = h(2:end); end
  if numel(h) == 6 && all(isstrprop(h, 'xdigit'))
    rgb(it,:) = hex2dec({h(1:2); h(3:4); h(5:6)})' / 255;
  end
end
