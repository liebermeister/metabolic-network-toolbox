function lch = rgb_to_oklch(rgb)

% lch = rgb_to_oklch(rgb)
%
% Convert sRGB colors to OKLCh (inverse of oklch_to_rgb).
%
% Input:   rgb   n x 3 matrix of sRGB values (between 0 and 1)
% Output:  lch   n x 3 matrix [hue, c, l]: hue as a fraction of the hue circle (0 to 1), chroma c,
%                lightness l
%
% See also oklch_to_rgb

lin = rgb / 12.92;
big = rgb > 0.04045;
lin(big) = ((rgb(big) + 0.055) / 1.055).^2.4;
l = 0.4122214708 * lin(:,1) + 0.5363325363 * lin(:,2) + 0.0514459929 * lin(:,3);
m = 0.2119034982 * lin(:,1) + 0.6806995451 * lin(:,2) + 0.1073969566 * lin(:,3);
s = 0.0883024619 * lin(:,1) + 0.2817188376 * lin(:,2) + 0.6299787005 * lin(:,3);
l = sign(l) .* abs(l).^(1/3); m = sign(m) .* abs(m).^(1/3); s = sign(s) .* abs(s).^(1/3);
L = 0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s;
a = 1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s;
b = 0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s;
lch = [mod(atan2(b, a) / (2 * pi), 1), sqrt(a.^2 + b.^2), L];
