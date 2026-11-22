function h = string_hash(strings)

% h = string_hash(strings)
%
% Convert strings (e.g. metabolite or reaction ids) into integer numbers between 0 and 2^32-1.
% The same string always gives the same number, in Matlab, Python and any other language
% (definition below); different strings give, practically, unrelated numbers.
%
% Definition (32-bit unsigned arithmetic, all operations modulo 2^32):
%   1. FNV-1a hash of the UTF-8 bytes b of the string:
%        h = 2166136261;  for each byte b:  h = (h XOR b) * 16777619
%   2. Final mixing (finalizer of MurmurHash3), so that similar strings such as 'met1' and 'met2'
%      give unrelated numbers in all bits:
%        h = h XOR (h >> 16);  h = h * 2246822507;  h = h XOR (h >> 13);  h = h * 3266489909;
%        h = h XOR (h >> 16)
%
% Input:   strings  string (char) or cell array of strings
% Output:  h        number (double, exact integer) or array of numbers (same size as the cell array)
%
% Test values: string_hash('') = 2872998923, string_hash('ATP') = 4138783297 (tests/test_string_colors.m)
%
% See also string_color, tree_colors

if ischar(strings) || isstring(strings) && isscalar(strings)
  h = string_hash_one(char(strings));
  return
end

h = zeros(size(strings));
for it = 1:numel(strings)
  h(it) = string_hash_one(char(strings{it}));
end


% ------------------------------------------------------------

function h = string_hash_one(s)

bytes = double(unicode2native(s, 'UTF-8'));
h = 2166136261;
for it = 1:length(bytes)
  h = mulmod32(bitxor(h, bytes(it)), 16777619);
end
h = bitxor(h, bitshift(h, -16));
h = mulmod32(h, 2246822507);
h = bitxor(h, bitshift(h, -13));
h = mulmod32(h, 3266489909);
h = bitxor(h, bitshift(h, -16));


function r = mulmod32(x, k)

% x * k modulo 2^32, computed exactly with doubles (all intermediate values < 2^53)
k_hi = floor(k / 65536);
k_lo = mod(k, 65536);
r = mod(mod(x * k_hi, 65536) * 65536 + x * k_lo, 4294967296);
