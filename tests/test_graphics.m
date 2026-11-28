% Tests for network graphics (folder 'graphics')

setup_test_path;
network = netgraph_make_graph(example_network);
nm = 6; nr = 5;

%% netgraph_draw: default settings
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
netgraph_draw(network);
assert(~isempty(findobj(gca,'Type','line')));

%% netgraph_draw: metabolite time courses as small curves (option metcurves, netgraph_metabolite_curves)
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
t = 0:10; V = (1:nm)' * sin(t/3); V(2,:) = nan;
netgraph_metabolite_curves(network, t, V, 'arrowstyle', 'none');
h = findobj(gca, 'Tag', 'netgraph_metcurves');
assert(numel(h) == nm - 1);                                    % row of nan values not shown
assert(numel(findobj(gca, 'Tag', 'netgraph_metcurves_fill')) == nm - 1);
y_extent = arrayfun(@(l) max(l.YData) - min(l.YData), h);
assert(max(y_extent) > min(y_extent));                          % common scale: larger changes, larger curves
clf; netgraph_draw(network, 'metcurves', V, 'metcurves_t', t, 'metcurves_scale', 'individual', 'metcurves_box', 0);
h = findobj(gca, 'Tag', 'netgraph_metcurves');
y_extent = arrayfun(@(l) max(l.YData) - min(l.YData), h);
assert(max(y_extent) - min(y_extent) < 1e-10 * max(y_extent));  % individual scales: same size
assert(isempty(findobj(gca, 'Tag', 'netgraph_metcurves_box')));

%% netgraph_draw: curved lines, with and without arrows
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
netgraph_draw(network, struct('straightlines',0,'arrowstyle','directions'));
assert(size(tagged_xdata('netgraph_arrows'),2) == nnz(network.N));
clf; netgraph_draw(network, struct('straightlines',0,'arrowstyle','none'));
% one line per edge (lines are separated by nan values), no arrows
assert(sum(isnan(tagged_xdata('netgraph_edges'))) == nnz(network.N));
assert(isempty(tagged_xdata('netgraph_arrows')));

%% netgraph_draw: metvaluesmax sets the scale of the symbols
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
gp = struct('metvalues',(1:6)'/10,'metstyle','box','metvaluesmin',0,'arrowstyle','none', ...
            'actstyle','none','metprintnames',0,'actprintnames',0);
width = zeros(1,2); maxvalues = [0.6, 1.2];
for it = 1:2
  clf; netgraph_draw(network, join_struct(gp, struct('metvaluesmax',maxvalues(it))));
  width(it) = max(symbol_widths('netgraph_metabolites'));
end
assert(abs(width(2)/width(1) - 0.5) < 0.05);

%% netgraph_draw: with showsign = 1, the colorbar is symmetric
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
netgraph_draw(network, struct('metvalues',(1:6)','colorbar',1,'arrowstyle','none'));
cb = findobj(fig,'Type','ColorBar');
assert(abs(cb.Limits(1) + cb.Limits(2)) < 10^-10 && cb.Limits(2) >= 6);

%% netgraph_draw: single arrows for positive and negative fluxes
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
for flux_sign = [1, -1]
  clf; netgraph_draw(network, struct('arrowstyle','fluxes','arrowvalues',flux_sign*ones(nr,1), ...
                                     'single_arrow',1,'actstyle','none','metprintnames',0,'actprintnames',0));
  assert(size(tagged_xdata('netgraph_arrows'),2) == nr);
end

%% netgraph_move: display settings are not stored in the network
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
moved = netgraph_move(network, 'none', struct('manual',0));
assert(strcmp(moved.graphics_par.arrowstyle, network.graphics_par.arrowstyle));

%% netgraph_make_graph: the random number generator is not changed
rng(5); a = rand;
rng(5); netgraph_make_graph(example_network); b = rand;
assert(a == b);

%% netgraph_make_graph: fixed positions in networks with more than 255 nodes
N = zeros(150,149);
for k = 1:149, N(k,k) = -1; N(k+1,k) = 1; end
n_nodes = 150 + 149;
x_fixed = round(100*rand(2,n_nodes))/100;
x_fixed(:,1) = [0;0]; x_fixed(:,2) = [1;1];
big = netgraph_make_graph(network_construct(N), [], [], (1:n_nodes)', x_fixed);
% positions are only rounded to a fine grid (spacing 0.01/sqrt(150))
assert(max(abs(big.graphics_par.x(:)-x_fixed(:))) < 10^-3);

%% netgraph_print_positions and netgraph_read_positions: elements missing in model or file
filename = [tempname '.tsv'];
cleanup = onCleanup(@() delete(filename));
netgraph_print_positions(network, filename, [0 0], 'replace file', 0);
other = network;
other.metabolites{1} = 'new_metabolite';
other.graphics_par.fixed(:) = 0; other.graphics_par.fixed(2) = 1;
[names, positions] = netgraph_print_positions(other, filename, [0 0], 'replace elements', 0);
t = sbtab_table_load(filename);
elements = sbtab_table_get_column(t,'Element');
assert(numel(elements) == nm + nr + 1);
assert(all(ismember([other.metabolites; other.actions], elements)));
netgraph_print_positions(other, filename, [0 0], 'add nonexistent', 0);
again = netgraph_read_positions(other, filename, [0 0], 1, 0);
assert(max(abs(again.graphics_par.x(:) - other.graphics_par.x(:))) < 10^-6);

%% netgraph_read_positions with KEGG IDs: compounds in several compartments (same KEGG ID) all get positions
kegg_network = network;
kegg_network.metabolite_KEGGID = strcat('C', arrayfun(@(i) sprintf('%05d', i), (1:nm)', 'UniformOutput', false));
kegg_network.metabolite_KEGGID(1:2) = {'C00009'};      % e.g. pi_c and pi_e
kegg_network.reaction_KEGGID = strcat('R', arrayfun(@(i) sprintf('%05d', i), (1:nr)', 'UniformOutput', false));
filename = [tempname '.tsv'];
cleanup = onCleanup(@() delete(filename));
fid = fopen(filename, 'w');
fprintf(fid, '!!SBtab TableID=''Position'' TableType=''Position''\n!Element\t!Element:Identifiers:kegg.compound\t!Position:x\t!Position:y\n');
for i = 1:nm, fprintf(fid, '%s\t%s\t%g\t%g\n', network.metabolites{i}, kegg_network.metabolite_KEGGID{i}, i, 10*i); end
for i = 1:nr, fprintf(fid, '%s\t\t%g\t%g\n', kegg_network.reaction_KEGGID{i}, 100+i, 200+i); end
fclose(fid);
again = netgraph_read_positions(kegg_network, filename, [0 0], 0, 1);
x = again.graphics_par.x;
assert(isequal(x(:,1:nm), [1:nm; 10*(1:nm)]));           % before 2026-11-23: metabolite 2 had no position
assert(isequal(x(:,nm+(1:nr)), [100+(1:nr); 200+(1:nr)]));

%% netgraph_split_metabolites: network without regulation matrix
plain = network;
if isfield(plain,'regulation_matrix'), plain = rmfield(plain,'regulation_matrix'); end
split = netgraph_split_metabolites(plain, {'S3'});
assert(numel(split.metabolites) == nm + 2);

%% netgraph_flux_movie and netgraph_movie: time bar and background colours
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
lastwarn('');
M = netgraph_flux_movie(network, [], ones(nr,1), 0, ...
                        struct('timebar',1,'n_frames',3,'use_background_colors',1,'background_colors',[1 0 0; 0 0 1]));
assert(numel(M) == 4);
assert(isempty(lastwarn));
M = netgraph_movie(network, [0 1 2], rand(nm,3), 'concentrations', 4, 0, ...
                   struct('use_background_colors',1,'background_colors',[1 1 1; 1 0 0]));
assert(numel(M) == 4);
M = netgraph_movie(network, [0 1 2], rand(nm,3), 'concentrations', 2, 1, struct('frame_capture','figure'));
F = getframe(gcf);
assert(numel(M) == 2 && isequal(size(M(1).cdata), size(F.cdata)));

%% synergy_network_plot: values for pairs of reactions
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
pair_values = [0 1 0 0 0; 1 0 -1 0 0; 0 -1 0 2 0; 0 0 2 0 0; 0 0 0 0 0];
synergy_network_plot(network, ones(nr,1), pair_values);
assert(numel(findobj(gca,'Type','line')) >= 3);

%% netgraph_concentrations in subplots: both subplots are kept
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
subplot(1,2,1); netgraph_concentrations(network, rand(nm,1), [], 1);
subplot(1,2,2); netgraph_concentrations(network, [], rand(nr,1), 1);
assert(numel(findobj(fig,'Type','axes')) == 2);

%% netgraph_draw: symbol sizes scale with the size of the layout
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
gp = struct('metvalues',ones(nm,1),'arrowstyle','none','actstyle','none','metprintnames',0,'actprintnames',0);
netgraph_draw(network, gp);
w1 = max(symbol_widths('netgraph_metabolites'));
big = network; big.graphics_par.x = 500 * big.graphics_par.x;
clf; netgraph_draw(big, gp);
w2 = max(symbol_widths('netgraph_metabolites'));
assert(abs(w2/w1 - 500) < 1);

%% netgraph_draw: all labels lie within the axis limits
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
netgraph_draw(network);
a = axis;
e = get(findobj(gca,'Type','text'), {'Extent'}); e = vertcat(e{:});
assert(all(e(:,1) >= a(1)) && all(e(:,1)+e(:,3) <= a(2)) && all(e(:,2) >= a(3)) && all(e(:,2)+e(:,4) <= a(4)));

%% netgraph_read_positions: elements missing in the file are placed near their neighbours
filename = [tempname '.tsv'];
cleanup = onCleanup(@() delete(filename));
netgraph_print_positions(network, filename, [0 0], 'replace file', 0);
other = network;
other.metabolites{3} = 'new_metabolite';
other.actions{3}     = 'new_reaction';
other = netgraph_read_positions(other, filename, [0 0], 1, 0);
x = other.graphics_par.x;
assert(all(isfinite(x(:))));
assert(norm(x(:,3) - x(:,nm+3)) > 0);
% the new reaction lies near its metabolite S4
assert(norm(x(:,nm+3) - x(:,4)) < norm(network.graphics_par.x(:,1) - network.graphics_par.x(:,6)));

%% netgraph_make_graph: names shown in graphics
n = network_construct([-1; 1]);
n.metabolites = {'Acetyl-CoA'; 'UDP-D-glucose'};
n = netgraph_make_graph(n);
assert(isequal(n.graphics_par.metnames, {'Acetyl-CoA'; 'UDP-glucose'}));

%% netgraph_draw: unknown fluxes (nan) are shown by grey diamonds
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
v = [1 nan 1 1 1]';
for single_arrow = [0 1]
  for straightlines = [1 0]
    clf; netgraph_draw(network, struct('arrowstyle','fluxes','arrowvalues',v,'single_arrow',single_arrow, ...
                                       'straightlines',straightlines,'actstyle','none'));
    % one diamond per edge of reaction 2 (S2-E2, E2-S3), or one diamond with single_arrow
    assert(size(tagged_xdata('netgraph_unknown_fluxes'),2) == (single_arrow == 0) * nnz(network.N(:,2)) + (single_arrow == 1));
    % arrows for the other reactions
    assert(size(tagged_xdata('netgraph_arrows'),2) == (single_arrow == 0) * (nnz(network.N) - nnz(network.N(:,2))) + (single_arrow == 1) * (nr-1));
  end
end

%% netgraph_make_graph: positions from a layout file
filename = [tempname '.tsv'];
cleanup = onCleanup(@() delete(filename));
netgraph_print_positions(network, filename, [0 0], 'replace file', 0);
n = netgraph_make_graph(example_network, [], [], [], [], filename);
assert(max(abs(n.graphics_par.x(:) - network.graphics_par.x(:))) < 10^-6);

%% Graphics options: struct, name-value pairs, and options in place of text_flag give the same result
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
c = (1:nm)'; v = ones(nr,1);
netgraph_concentrations(network, c, v, 1, struct('metprintnames',0,'actprintnames',1,'FontSize',12));
n1 = numel(findobj(gca,'Type','text'));
clf; netgraph_concentrations(network, c, v, 1, 'metprintnames', 0, 'actprintnames', 1, 'FontSize', 12);
n2 = numel(findobj(gca,'Type','text'));
clf; netgraph_concentrations(network, c, v, struct('colorbar',1));
assert(n1 == n2 && n1 == nr);
assert(~isempty(findobj(fig,'Type','ColorBar')));
assert(isempty(findobj(gca,'Type','text')));
clf; netgraph_concentrations(network, c, v, 'colorbar', 1);
assert(~isempty(findobj(fig,'Type','ColorBar')));

%% Graphics options: upper/lower case is corrected, 'Rotation' is accepted, unknown names give a warning
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
netgraph_draw(network, 'fontsize', 13, 'Rotation', 30, 'metprintnames', 1, 'actprintnames', 0);
t = findobj(gca,'Type','text');
assert(all(cell2mat(get(t,'FontSize')) == 13) && all(cell2mat(get(t,'Rotation')) == 30));
lastwarn('');
clf; netgraph_draw(network, 'no_such_option_for_testing', 1);
[~, id] = lastwarn;
assert(strcmp(id, 'mnt:netgraph:unknownOption'));

%% netgraph_draw: values, standard deviations, edge and regulation symbols
fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
netgraph_draw(network, struct('metvalues',[1 2 nan 4 5 6]','metvalues_std',0.1*ones(nm,1),'metstyle','box_std', ...
                              'actvalues',(1:nr)','actstyle','box','actprintvalues',1, ...
                              'edgevalues',sparse(double(network.N~=0)),'arrowstyle','none'));
assert(size(tagged_xdata('netgraph_metabolites'),2) == nm);
assert(size(tagged_xdata('netgraph_metabolites_std'),2) == nm);
assert(size(tagged_xdata('netgraph_reactions'),2) == nr);
assert(size(tagged_xdata('netgraph_edge_symbols'),2) == nnz(network.N));
assert(numel(findobj(gca,'Type','text')) >= nr);
reg = network;
reg.regulation_matrix = sparse(nr,nm); reg.regulation_matrix(1,3) = 1; reg.regulation_matrix(2,5) = -1;
clf; netgraph_draw(reg, 'show_regulation', 1, 'regulationvalues', reg.regulation_matrix);
assert(~isempty(tagged_xdata('netgraph_activation')) && ~isempty(tagged_xdata('netgraph_inhibition')));
assert(size(tagged_xdata('netgraph_regulation_symbols'),2) == 2);

%% netgraph_read_escher_map: positions from an Escher map
a = network.actions;
json = ['[{"map_name":"test"},{"reactions":{' ...
        '"0":{"bigg_id":"' a{1} '","name":"r1","segments":{"0":{"from_node_id":"1","to_node_id":"11"},"1":{"from_node_id":"11","to_node_id":"3"}}},' ...
        '"1":{"bigg_id":"' a{2} '","name":"r2","segments":{"0":{"from_node_id":"2","to_node_id":"12"},"1":{"from_node_id":"12","to_node_id":"3"}}},' ...
        '"2":{"bigg_id":"' a{3} '","name":"r3","segments":{"0":{"from_node_id":"3","to_node_id":"13"},"1":{"from_node_id":"13","to_node_id":"5"}}},' ...
        '"3":{"bigg_id":"R_four","name":"r4","segments":{"0":{"from_node_id":"5","to_node_id":"14"},"1":{"from_node_id":"14","to_node_id":"6"}}},' ...
        '"4":{"bigg_id":"EXTRA","name":"extra","segments":{"0":{"from_node_id":"4","to_node_id":"15"}}}},' ...
        '"nodes":{' ...
        '"1":{"node_type":"metabolite","x":0,"y":0,"bigg_id":"S1_c","name":"s1","node_is_primary":true},' ...
        '"2":{"node_type":"metabolite","x":0,"y":200,"bigg_id":"S2_c","name":"s2","node_is_primary":true},' ...
        '"3":{"node_type":"metabolite","x":100,"y":100,"bigg_id":"S3_c","name":"s3","node_is_primary":true},' ...
        '"4":{"node_type":"metabolite","x":500,"y":500,"bigg_id":"S3_c","name":"s3","node_is_primary":false},' ...
        '"5":{"node_type":"metabolite","x":300,"y":100,"bigg_id":"S4_c","name":"s4","node_is_primary":true},' ...
        '"6":{"node_type":"metabolite","x":400,"y":0,"bigg_id":"S5_c","name":"s5","node_is_primary":true},' ...
        '"7":{"node_type":"metabolite","x":400,"y":200,"bigg_id":"S6_e","name":"s6","node_is_primary":true},' ...
        '"11":{"node_type":"midmarker","x":50,"y":50},"12":{"node_type":"midmarker","x":50,"y":150},' ...
        '"13":{"node_type":"midmarker","x":200,"y":100},"14":{"node_type":"midmarker","x":350,"y":50},' ...
        '"15":{"node_type":"midmarker","x":450,"y":450}},"text_labels":{},"canvas":{"x":0,"y":0,"width":500,"height":500}}]'];
escher_file = [tempname '.json'];
layout_file = [tempname '.tsv'];
cleanup = onCleanup(@() delete(escher_file, layout_file));
fid = fopen(escher_file, 'w'); fprintf(fid, '%s', json); fclose(fid);
given = repmat({''}, nr, 1); given{4} = 'R_four';
[n, report] = netgraph_read_escher_map(example_network, escher_file, layout_file, struct('reaction_ids', {given}, 'hide_unmatched', 1));
x = n.graphics_par.x;
% Escher y axis points downwards; positions are scaled by the size of the map (500)
assert(max(abs(x(:,3) - [0.2; 0.8])) < 1e-12);       % primary copy of S3
assert(max(abs(x(:,nm+4) - [0.7; 0.9])) < 1e-12);    % reaction given in options
assert(all(isfinite(x(:,nm+5))));                    % not in the map: placed near its neighbours
assert(isequal(report.metabolites.EscherID', {'S1_c','S2_c','S3_c','S4_c','S5_c','S6_e'}));
assert(isequal(report.reactions.MatchedBy', {'ID','ID','ID','given',''}));
assert(report.metabolites.Copies(3) == 2);
assert(isequal(report.unused_reactions, {'EXTRA'}));
assert(isequal(n.graphics_par.actinvisible(:)', [0 0 0 0 1]));
again = netgraph_read_positions(example_network, layout_file);
assert(max(abs(again.graphics_par.x(:) - x(:))) < 1e-6);
assert(isequal(again.graphics_par.fixed(:)', [ones(1,nm+4), 0]));

%% Layout colours: column !Color (hex codes) written by netgraph_layout_table and read by netgraph_read_positions
assert(isequal(rgb_to_hex(hex_to_rgb({'#ff1493'; 'FFFFFF'})), {'#ff1493'; '#ffffff'}));
assert(all(isnan(hex_to_rgb({''; 'red'})), 'all'));
coloured = netgraph_make_graph(example_network);
coloured.graphics_par.layout_actcolors = nan(nr, 3);
coloured.graphics_par.layout_actcolors(2,:) = [1 0 0.5];
coloured.graphics_par.layout_actcolors(5,:) = [0 0 0];
layout_table = netgraph_layout_table(coloured);
hex = sbtab_table_get_column(layout_table, 'Color');
assert(isempty(hex{nm+1}) && strcmp(hex{nm+2}, '#ff0080') && strcmp(hex{nm+5}, '#000000'));
again = netgraph_read_positions(netgraph_make_graph(example_network), layout_table, [0 0], 0);
assert(all(isnan(again.graphics_par.layout_metcolors), 'all'));
assert(max(abs(again.graphics_par.layout_actcolors(2,:) - [1 0 128/255])) < 1e-12);
assert(all(isnan(again.graphics_par.layout_actcolors([1 3 4],:)), 'all'));
% without colours: no Color column, no colour fields
assert(~sbtab_table_has_column(netgraph_layout_table(network), 'Color'));
plain = netgraph_read_positions(netgraph_make_graph(example_network), netgraph_layout_table(network), [0 0], 0);
assert(~isfield(plain.graphics_par, 'layout_actcolors'));

% ------------------------------------------------------------------
% Graphics elements of one kind are drawn as one object (with a tag);
% each column of XData is one symbol

function X = tagged_xdata(tag)
  h = findobj(gca,'Tag',tag);
  X = [];
  if ~isempty(h), X = get(h,'XData'); end
end

function w = symbol_widths(tag)
  X = tagged_xdata(tag);
  w = max(X,[],1) - min(X,[],1);
end
