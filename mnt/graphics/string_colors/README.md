# Nametone: colors from names, and colors for trees

"Nametone" colors: functions that turn a string (e.g. the id of a metabolite, reaction or protein) into a color, so that
the same id gets the same color in every plot, program and language, and colors for the nodes of a
tree (e.g. protein categories and proteins in a proteomap) in which sub-branches inherit the color
tone of their parent branch.

Demo: `mnt_example_string_colors` (folder `mnt/demo`). Tests: `tests/test_string_colors.m`.
Python implementation (same results, standard library only; tests and demo):
`~/projekte/metabolic-modeling-tools/string-colors-python/` (temporary location).

| Function | Purpose |
|---|---|
| `string_hash` | string -> integer between 0 and 2^32-1 |
| `string_color` | string -> color (RGB, color coordinates, hex code) |
| `string_color_options` | settings (presets `'line'`, `'bright'`, `'map'`; color spaces HSV and OKLCh) |
| `tree_colors` | colors of all nodes of a tree, from the leaves' paths |
| `coords_to_rgb` | color coordinates (e.g. after changing one of them) -> RGB |
| `oklch_to_rgb`, `rgb_to_oklch` | conversion between OKLCh and sRGB |
| `rgb_to_hex` | RGB -> hex code `#rrggbb` |

## The formulas (proposed standard)

Anyone who implements these steps with the same settings gets the same colors.

### 1. String -> number

32-bit unsigned arithmetic (all operations modulo 2^32), on the UTF-8 bytes `b` of the string:

    h = 2166136261
    for each byte b:  h = (h XOR b) * 16777619          (FNV-1a)
    h = h XOR (h >> 16);  h = h * 2246822507             (MurmurHash3 finalizer:
    h = h XOR (h >> 13);  h = h * 3266489909              makes similar strings such as
    h = h XOR (h >> 16)                                   'met1' and 'met2' unrelated)

Both parts are standard, published hash functions (FNV-1a: Fowler, Noll, Vo; finalizer: MurmurHash3,
Austin Appleby). Test values: `''` -> 2872998923, `'ATP'` -> 4138783297, `'glucose'` -> 2807474831.

### 2. Number -> color

Three numbers between 0 and 1 from the bits of `h`:

    u1 = floor(h / 2^20) / 2^12           (highest 12 bits)
    u2 = mod(floor(h / 2^10), 2^10) / 2^10
    u3 = mod(h, 2^10) / 2^10              (lowest 10 bits)

Color coordinates, in one of two color spaces (option `color_space`). The hue is the same in both:

    hue = mod(hue_offset + hue_range * u1, 1)       (fraction of the hue circle)

* `'hsv'` (default): saturation and value (brightness), both between 0 and 1

      s = s_min + (s_max - s_min) * u2
      v = v_min + (v_max - v_min) * u3

  then the standard HSV -> RGB conversion (Matlab `hsv2rgb`, Python `colorsys.hsv_to_rgb`).
* `'oklch'`: chroma (color intensity) and lightness in the perceptual color space Oklab
  (B. Ottosson 2020; used in CSS), in polar coordinates

      c = c_min + (c_max - c_min) * u2
      l = l_min + (l_max - l_min) * u3

  then Oklab (l, a = c cos(2 pi hue), b = c sin(2 pi hue)) -> linear sRGB -> sRGB, with Ottosson's
  matrices (`oklch_to_rgb`). Colors that the screen cannot show (a linear sRGB value outside [0, 1])
  get a lower chroma: bisection between 0 and c, 30 steps, keeping the largest chroma inside.

Finally the hex code, with each channel rounded as `floor(255 * x + 0.5)`.

Optional (`brightness_levels` = n >= 2; default 0: off): before step 3, `u3 = floor(n * u3) / (n - 1)`,
i.e. n equally spaced levels of `v` (or `l`). This raises the typical difference between colors (by
about 15% with 3 levels), but two strings of similar hue on the same level then differ in nothing, so
the closest pairs of a list get closer: against those, use `min_distance`.

### Optional: distinct colors for a list of strings

Option `min_distance` (default 0: off; recommended 0.05). The distinct strings of the list are processed
in sorted order (by character codes). If the color of a string is closer than `min_distance` to the
color of an earlier string (Euclidean distance in Oklab, between `[l, c cos(2 pi hue), c sin(2 pi hue)]`
of the shown colors; 0.02 is just noticeable, 0.1 clearly different, black-white 1), the strings
`name#1`, `name#2`, ... (up to `name#<max_retries>`, default 20) are used instead, until the color is far
enough; if no try is far enough, the try with the largest distance is used (the first one in case of
ties). The fifth output of `string_color` gives the strings actually used.

So most strings keep their standard color, the result is deterministic, but the colors of recolored
strings depend on the list. With 0.05, typically 1-2 colors of 12 change and the distance of the closest
pair about doubles; with 0.1, about half of the colors change (the presets do not have room for 12
colors that far apart). Not used in `tree_colors` (there, a node's color depends only on its path).

Both color spaces have three numbers with a clear meaning: to make a color darker or paler while
keeping its hue, change only the second or third number (`coords_to_rgb` converts back to RGB).
The difference: in HSV, equal numbers do not look equal (yellow and green look much lighter than blue
at the same `v`; hue steps look larger between orange and green than between blue and purple). In
OKLCh, equal steps look about equally large, so colors of one preset have a more even lightness and
intensity, and the colors of lines are equally easy to see.

| Preset | HSV: `s` | HSV: `v` | OKLCh: `c` | OKLCh: `l` | Use |
|---|---|---|---|---|---|
| `'line'` | 0.55-1 | 0.45-0.8 | 0.10-0.20 | 0.45-0.65 | lines and symbols on white (clearly darker than white) |
| `'bright'` | 0.65-1 | 0.85-1 | 0.15-0.26 | 0.62-0.80 | bright, saturated lines and symbols |
| `'map'` | 0.3-0.6 | 0.8-0.95 | 0.07-0.14 | 0.74-0.88 | areas (proteomaps, treemaps), can carry black text |

All presets: `color_space` `'hsv'`, `hue_offset` 0, `hue_range` 1. A narrow hue range (e.g.
`hue_offset` 0.55, `hue_range` 0.15 in HSV) gives shades of one color (here: blues).

### 3. Colors in a tree

The tree is given by the paths of its leaves (e.g. `Metabolism/Carbohydrate metabolism/Glycolysis/pgk`).
Each node has its own color, from its name (step 2). Then, from the top down:

* top-level nodes (depth 1): a given color (table provided by the user), otherwise their own color;
* a node at depth d >= 2, with parent color (H, X2, X3) and own color (h, x2, x3), where
  (x2, x3) = (s, v) in HSV and (c, l) in OKLCh:

      [w_hue, w_2, w_3] = mix_weights * mix_decay^(d-2)
      dh   = mod(h - H + 0.5, 1) - 0.5      (hue difference, the short way around the hue circle)
      hue' = mod(H + w_hue * dh, 1)
      x2'  = X2 + w_2 * (x2 - X2)
      x3'  = X3 + w_3 * (x3 - X3)

* a node that is in the table of given colors (at any depth) gets the given color.

So each node is a mixture of its parent's color and its own color. The hue weight is small, so a
branch stays close to the hue of its parent (at most `w_hue / 2` of the hue circle away); the weights
for saturation and brightness (or chroma and lightness) are larger, so siblings are easy to tell
apart. Deeper levels deviate less (`mix_decay`). Defaults (all presets): `mix_weights` = [0.15 0.6 0.6], `mix_decay` = 0.6.

The color of a node depends only on its path and the settings, not on the rest of the tree: adding or
removing other proteins or categories does not change it.

## Similar methods

* Colors from strings by hashing are common in software (e.g. user avatars and labels), for example the
  JavaScript library color-hash (npm; also Ruby and Elixir versions): hue from a hash (in old versions
  `hash % 359`, now SHA-256), saturation and lightness picked from short lists of values (default
  0.35, 0.5, 0.65), in HSL. Nametone differs in: a fully specified hash and color formula meant to be
  re-implemented identically in any language (with test values), a perceptual color space option,
  presets for lines and areas, optional de-collision for lists, and colors for trees.
* Colors for trees: "Tree Colors" (M. Tennekes, E. de Jonge, IEEE TVCG 20:2072-2081, 2014; R package
  treemap, function treecolors): hue ranges in HCL color space are divided among the children of each
  node, recursively, with chroma and luminance changing with depth. There, colors depend on the whole
  tree (number and order of siblings), and siblings get evenly spread hues; in nametone, a node's color
  depends only on its own path (names), so it stays the same when the tree changes.

## History

This replaces the colors of the proteomaps (`make_protein_colormap.m` in `proteomaps-workflow`):
there, the second-level categories had colors from a table, the top level got the mean color of its
children, and the levels below were random perturbations of the parent color in RGB (size 0.05 and
0.02), with random numbers seeded by the sum of the character codes of the name (Matlab-specific, and
anagrams get the same color).
