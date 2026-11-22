function hex = rgb_to_hex(rgb)

% hex = rgb_to_hex(rgb)
%
% Hex color codes '#rrggbb' of RGB colors.
%
% Input:   rgb   n x 3 matrix of RGB values (between 0 and 1)
% Output:  hex   cell array (n x 1) of strings; each channel is rounded as floor(255 * x + 0.5)
%                (the same in Matlab and Python)

k   = floor(255 * rgb + 0.5);
hex = cell(size(rgb, 1), 1);
for it = 1:size(rgb, 1)
  hex{it} = sprintf('#%02x%02x%02x', k(it,1), k(it,2), k(it,3));
end
