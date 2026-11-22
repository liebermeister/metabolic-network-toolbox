function [rgb, lch] = oklch_to_rgb(lch)

% [rgb, lch] = oklch_to_rgb(lch)
%
% Convert OKLCh colors (perceptual color space Oklab, B. Ottosson 2020, in polar coordinates; also used
% in CSS) to sRGB.
%
% Input:   lch   n x 3 matrix [hue, c, l]: hue as a fraction of the hue circle (0 to 1), chroma c
%                (0 = grey), lightness l (0 = black, 1 = white). (The order hue, c, l corresponds to the
%                order hue, s, v of HSV colors in string_color.)
% Output:  rgb   n x 3 matrix of sRGB values (between 0 and 1)
%          lch   the colors actually shown: colors outside the sRGB range (the screen) get a lower chroma
%
% Formula: a = c * cos(2 pi hue), b = c * sin(2 pi hue); Oklab (l, a, b) -> linear sRGB (Ottosson's
% matrices) -> sRGB (standard transfer function). If a linear sRGB value lies outside [0, 1], the chroma
% is reduced by bisection (30 steps, between 0 and c; the largest chroma found inside is used).
%
% See also rgb_to_oklch, string_color

for it = 1:size(lch, 1)
  lin = oklch_to_linear(lch(it, :));
  if any(lin < 0 | lin > 1)
    lo = 0; hi = lch(it, 2);
    for k = 1:30
      mid = (lo + hi) / 2;
      lin = oklch_to_linear([lch(it, 1), mid, lch(it, 3)]);
      if any(lin < 0 | lin > 1), hi = mid; else, lo = mid; end
    end
    lch(it, 2) = lo;
  end
end
rgb = zeros(size(lch, 1), 3);
for it = 1:size(lch, 1)
  lin = min(max(oklch_to_linear(lch(it, :)), 0), 1);
  rgb(it, :) = linear_to_srgb(lin);
end


% ------------------------------------------------------------

function lin = oklch_to_linear(x)

a  = x(2) * cos(2 * pi * x(1));
b  = x(2) * sin(2 * pi * x(1));
l_ = x(3) + 0.3963377774 * a + 0.2158037573 * b;
m_ = x(3) - 0.1055613458 * a - 0.0638541728 * b;
s_ = x(3) - 0.0894841775 * a - 1.2914855480 * b;
l = l_^3; m = m_^3; s = s_^3;
lin = [ 4.0767416621 * l - 3.3077115913 * m + 0.2309699292 * s, ...
       -1.2684380046 * l + 2.6097574011 * m - 0.3413193965 * s, ...
       -0.0041960863 * l - 0.7034186147 * m + 1.7076147010 * s];


function y = linear_to_srgb(x)

y = 12.92 * x;
big = x > 0.0031308;
y(big) = 1.055 * x(big).^(1/2.4) - 0.055;
