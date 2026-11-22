% Tests for the string colors (folder graphics/string_colors)
%
% The reference values were computed with the independent Python implementation of the same formulas
% (string_colors.py; README.md in graphics/string_colors); they must not change.

setup_test_path;

%% string_hash: reference values (same in Matlab and Python)
assert(string_hash('') == 2872998923);
assert(string_hash('ATP') == 4138783297);
assert(string_hash('glucose') == 2807474831);
assert(string_hash('R00200') == 170339685);
assert(string_hash(char([83 228 117 114 101])) == 1035499723);    % non-ASCII (UTF-8 bytes)
assert(isequal(string_hash({'ATP'; 'glucose'}), [4138783297; 2807474831]));

%% string_color: reference values, presets and color spaces
ids = {'ATP', 'glucose', 'R00200'};
[rgb, x, hex] = string_color(ids, 'line');
assert(max(max(abs(x - [0.963623 0.572852 0.647217; 0.653564 0.737207 0.673877; 0.039551 0.751709 0.572021]))) < 1e-6);
assert(isequal(hex, {'#a5465b'; '#2d37ac'; '#923e24'}));
assert(max(max(abs(rgb - hsv2rgb(x)))) < 1e-12);
[~, ~, hex] = string_color(ids, 'bright');  assert(isequal(hex, {'#ee4f72'; '#3140f1'; '#e6582c'}));
[~, ~, hex] = string_color(ids, 'map');     assert(isequal(hex, {'#e29aaa'; '#838be4'; '#d9917b'}));
ok = @(p) string_color_options(p, struct('color_space', 'oklch'));
[~, x, hex] = string_color(ids, ok('line'));   assert(isequal(hex, {'#a15a81'; '#0084b8'; '#ac3d4f'}));
assert(max(abs(x(1,:) - [0.963623 0.105078 0.562695])) < 1e-6);
assert(max(abs(x(2,:) - [0.653564 0.123084 0.577930])) < 1e-6);   % chroma reduced (outside sRGB)
[~, ~, hex] = string_color(ids, ok('bright')); assert(isequal(hex, {'#e979b8'; '#00b7fd'; '#fb5772'}));
[~, ~, hex] = string_color(ids, ok('map'));    assert(isequal(hex, {'#e8b1cd'; '#85d2ff'; '#f49fa6'}));

%% OKLCh conversion: round trip and in-gamut colors unchanged
rgb = [0.2 0.5 0.8; 1 0 0; 0.9 0.9 0.1; 0.5 0.5 0.5];
[rgb2, lch2] = oklch_to_rgb(rgb_to_oklch(rgb));
assert(max(max(abs(rgb2 - rgb))) < 1e-6);
assert(max(max(abs(coords_to_rgb(lch2, 'oklch') - rgb))) < 1e-6);
lch = rgb_to_oklch([1 1 1; 0 0 0]);
assert(max(abs(lch(:,3) - [1; 0])) < 1e-6 && all(lch(:,2) < 1e-6));

%% string_color: settings define the ranges
options = string_color_options('line', struct('hue_offset', 0.5, 'hue_range', 0.1, 'v_max', 0.5));
[~, x] = string_color(arrayfun(@(i) sprintf('met%d', i), 1:200, 'UniformOutput', false), options);
assert(all(x(:,1) >= 0.5 & x(:,1) < 0.6));
assert(all(x(:,2) >= 0.55 & x(:,2) <= 1 & x(:,3) >= 0.45 & x(:,3) <= 0.5));
options = string_color_options('bright', struct('color_space', 'oklch'));
[rgb, x] = string_color(arrayfun(@(i) sprintf('met%d', i), 1:200, 'UniformOutput', false), options);
assert(all(x(:,2) <= 0.26 & x(:,3) >= 0.62 & x(:,3) <= 0.80) && all(rgb(:) >= 0 & rgb(:) <= 1));

%% tree_colors: top level given, children follow the mixing formula
paths = {'A/x/leaf1', 'A/x/leaf2', 'A/y', 'B/z'};
r = tree_colors(paths, 'map', {'A', [1 0 0]});
assert(isequal(r.nodes, {'A'; 'A/x'; 'A/x/leaf1'; 'A/x/leaf2'; 'A/y'; 'B'; 'B/z'}));
assert(isequal(r.depth', [1 2 3 3 2 1 2]) && isequal(r.parent', [0 1 2 2 1 0 6]));
assert(max(abs(r.coords(1,:) - [0 1 1])) < 1e-12);
o = string_color_options('map');
[~, own] = string_color('x', o);
dh = mod(own(1) - 0 + 0.5, 1) - 0.5;
w = o.mix_weights;
expected = [mod(w(1) * dh, 1), 1 + w(2) * (own(2) - 1), 1 + w(3) * (own(3) - 1)];
assert(max(abs(r.coords(2,:) - expected)) < 1e-12);
[~, own_b] = string_color('B', o);
assert(max(abs(r.coords(6,:) - own_b)) < 1e-12);               % no given color: own color
assert(isequal(r.leaf_hex, r.hex([3 4 5 7])));

%% tree_colors: a node's color depends only on its path; OKLCh reference values
r  = tree_colors({'A/x/leaf1', 'A/x/leaf2', 'A/y', 'B/z'}, 'map', {'A', [1 0 0]});
r2 = tree_colors({'A/x/leaf1', 'C/q'}, 'map', {'A', '#ff0000'});
assert(isequal(r2.hex(1:3), r.hex(1:3)));
paths = {'Metabolism/Central carbon/Glycolysis/pgk', 'Metabolism/Central carbon/TCA/gltA'};
r = tree_colors(paths, struct('color_space', 'oklch'), {'Metabolism', '#4d8fd6'});
assert(isequal(r.hex(1:3), {'#4d8fd6'; '#7ab5f1'; '#70bdf0'}));

%% options brightness_levels and min_distance (off by default; reference values from Python)
ids = {'glucose', 'G6P', 'F6P', 'FBP', 'DHAP', 'GAP', 'BPG', '3PG', 'PEP', 'pyruvate', 'ATP', 'NADH'};
o = string_color_options('line');
assert(o.brightness_levels == 0 && o.min_distance == 0 && o.max_retries == 20);
[~, x, hex] = string_color({'ATP', 'glucose', 'R00200'}, string_color_options('line', struct('brightness_levels', 3)));
assert(isequal(hex, {'#9f4458'; '#2a339f'; '#9f4428'}) && max(abs(x(:,3) - 0.625)) < 1e-12);
[~, ~, hex, ~, keys] = string_color(ids, string_color_options('line', struct('min_distance', 0.05)));
assert(isequal(keys([1 2 11]), {'glucose#1'; 'G6P'; 'ATP'}) && sum(~strcmp(keys, ids')) == 1);
assert(isequal(hex([1 2 11]), {'#29815d'; '#1933a5'; '#a5465b'}));
[~, ~, hex, ~, keys] = string_color([ids, {'ATP'}], string_color_options('line', struct('color_space', 'oklch', 'min_distance', 0.05)));
assert(strcmp(keys{1}, 'glucose#1') && strcmp(hex{13}, hex{11}));    % repeated string: same color
