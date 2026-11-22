% MNT_EXAMPLE_STRING_COLORS Colors from names (string_color) and colors in a tree (tree_colors)
%
% Shows the presets 'line', 'bright' and 'map' in the color spaces HSV and OKLCh (perceptual).
% For the formulas, see mnt/graphics/string_colors/README.md

ids = {'glucose', 'G6P', 'F6P', 'FBP', 'DHAP', 'GAP', 'BPG', '3PG', 'PEP', 'pyruvate', 'ATP', 'NADH'};
t   = linspace(0, 10, 200);
curve = @(it) (1 + 0.1 * it) * (1 - exp(-t / (0.6 * it)));

% -------------------------------------------------------------------------
% 1. Line plots: each metabolite gets the color of its id (the same in every plot and program)

figure(1); clf; set(gcf, 'Position', [50 50 1000 750]);
presets = {'line', 'bright'}; spaces = {'hsv', 'oklch'};
for ip = 1:2
  for is = 1:2
    options = string_color_options(presets{ip}, struct('color_space', spaces{is}));
    rgb = string_color(ids, options);
    subplot(2, 2, 2 * (ip - 1) + is); hold on;
    for it = 1:length(ids), plot(t, curve(it), 'LineWidth', 2.5, 'Color', rgb(it, :)); end
    title(sprintf('preset ''%s'', color space ''%s''', presets{ip}, spaces{is}), 'Interpreter', 'none');
    if ip == 1 && is == 1, legend(ids, 'Location', 'southeast', 'FontSize', 7); end
  end
end

% -------------------------------------------------------------------------
% 2. Color swatches of many ids: OKLCh gives colors of more even lightness and intensity

many = arrayfun(@(i) sprintf('met%d', i), 1:40, 'UniformOutput', false);
figure(2); clf; set(gcf, 'Position', [50 50 1000 420]); hold on; axis off;
row = 0; labels = {};
for preset = {'line', 'bright', 'map'}
  for cs = spaces
    rgb = string_color(many, string_color_options(preset{1}, struct('color_space', cs{1})));
    for it = 1:length(many)
      rectangle('Position', [it - 1, -row, 0.95, 0.9], 'FaceColor', rgb(it, :), 'EdgeColor', 'none');
    end
    text(-0.5, -row + 0.45, sprintf('%s, %s', preset{1}, cs{1}), 'HorizontalAlignment', 'right', 'Interpreter', 'none');
    row = row + 1;
  end
end
axis([-8 40 -row + 1 1]); title('string\_color of met1 ... met40');

% -------------------------------------------------------------------------
% 2b. Optional settings against similar colors (both off by default): brightness levels, and a minimal
%     distance between the colors of a list (colors too close to another one are replaced)

figure(5); clf; set(gcf, 'Position', [50 50 1100 330]);
variants = {struct, struct('brightness_levels', 3), struct('min_distance', 0.05)};
names    = {'default', 'brightness\_levels 3', 'min\_distance 0.05'};
for iv = 1:3
  [rgb, ~, ~, ~, keys] = string_color(ids, string_color_options('line', variants{iv}));
  subplot(1, 3, iv); hold on;
  for it = 1:length(ids), plot(t, curve(it), 'LineWidth', 2.5, 'Color', rgb(it, :)); end
  changed = ids(~strcmp(keys(:)', ids));
  title(sprintf('preset ''line'', %s', names{iv}));
  if ~isempty(changed), xlabel(['recolored: ' strjoin(changed, ', ')]); end
end

% -------------------------------------------------------------------------
% 3. Changing a color afterwards: change one coordinate, keep the hue

[~, x] = string_color(ids, 'line');
x(:, 3) = 0.7 * x(:, 3);                                   % darker (v in HSV)
figure(3); clf; set(gcf, 'Position', [50 50 1000 330]);
subplot(1, 2, 1); hold on;
for it = 1:length(ids), plot(t, curve(it), 'LineWidth', 2.5, 'Color', coords_to_rgb(x(it, :), 'hsv')); end
title('preset ''line'', v multiplied by 0.7');
options = string_color_options('line', struct('hue_offset', 0.45, 'hue_range', 0.25));
subplot(1, 2, 2); hold on;
for it = 1:length(ids), plot(t, curve(it), 'LineWidth', 2.5, 'Color', string_color(ids{it}, options)); end
title('preset ''line'', hue\_offset 0.45, hue\_range 0.25');

% -------------------------------------------------------------------------
% 4. Tree (e.g. a proteomap): the top-level categories get predefined colors,
%    sub-categories and proteins inherit the color tone of their parent

paths = {'Metabolism/Central carbon metabolism/Glycolysis/pgk', ...
         'Metabolism/Central carbon metabolism/Glycolysis/pykF', ...
         'Metabolism/Central carbon metabolism/Glycolysis/gapA', ...
         'Metabolism/Central carbon metabolism/TCA cycle/gltA', ...
         'Metabolism/Central carbon metabolism/TCA cycle/sdhA', ...
         'Metabolism/Central carbon metabolism/TCA cycle/mdh', ...
         'Metabolism/Amino acid metabolism/Serine/serA', ...
         'Metabolism/Amino acid metabolism/Serine/serC', ...
         'Metabolism/Amino acid metabolism/Lysine/lysA', ...
         'Genetic information processing/Translation/Ribosome/rplA', ...
         'Genetic information processing/Translation/Ribosome/rplB', ...
         'Genetic information processing/Translation/Ribosome/rpsA', ...
         'Genetic information processing/Translation/Elongation/tufA', ...
         'Genetic information processing/Transcription/RNA polymerase/rpoA', ...
         'Genetic information processing/Transcription/RNA polymerase/rpoB', ...
         'Genetic information processing/Folding/Chaperones/groL', ...
         'Environmental information processing/Transport/ABC transporters/malE', ...
         'Environmental information processing/Transport/PTS/ptsG', ...
         'Environmental information processing/Signaling/Two-component/ompR'};

% predefined colors of the top-level categories (RGB or hex code; categories without a given
% color get their string color)
given_colors = {'Metabolism',                     '#4d8fd6'; ...
                'Genetic information processing', '#d9a34a'};

figure(4); clf; set(gcf, 'Position', [50 50 1100 850]);
for is = 1:2
  r = tree_colors(paths, string_color_options('map', struct('color_space', spaces{is})), given_colors);
  subplot(2, 1, is);
  draw_tree_colors(r);
  title(sprintf('tree\\_colors, preset ''map'', color space ''%s'' (each row is one level of the tree)', spaces{is}));
end

% the table of all node colors (OKLCh)
disp(table(r.nodes, r.hex, 'VariableNames', {'Node', 'Color'}));


% -------------------------------------------------------------------------

function draw_tree_colors(r)

% icicle plot: one row per level, each leaf has width 1, each node spans its leaves
nn = length(r.nodes);
is_leaf = ~ismember((1:nn)', r.parent);
x0 = zeros(nn, 1); x1 = zeros(nn, 1); pos = 0;
for k = 1:nn                       % leaves in the order of first appearance
  if is_leaf(k), x0(k) = pos; x1(k) = pos + 1; pos = pos + 1; end
end
for d = max(r.depth)-1:-1:1        % inner nodes span their children
  for k = find(r.depth == d & ~is_leaf)'
    ch = find(r.parent == k);
    x0(k) = min(x0(ch)); x1(k) = max(x1(ch));
  end
end
hold on; axis off;
for k = 1:nn
  y = max(r.depth) - r.depth(k);
  rectangle('Position', [x0(k), y, x1(k) - x0(k), 1], 'FaceColor', r.rgb(k, :), 'EdgeColor', 'w', 'LineWidth', 1.5);
  if is_leaf(k), rot = 90; else, rot = 0; end
  text((x0(k) + x1(k)) / 2, y + 0.5, r.names{k}, 'HorizontalAlignment', 'center', 'Rotation', rot, 'FontSize', 8, 'Interpreter', 'none');
end
axis([0 pos 0 max(r.depth)]);
end
