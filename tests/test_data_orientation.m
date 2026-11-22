function tests = test_data_orientation

% Tests for the conversion of data tables to the reaction orientation of a model
% (functions in mnt/data_orientation; needs the SBtab toolbox)
%
% Run:  results = runtests('test_data_orientation')

tests = functiontests(localfunctions);


% ------------------------------------------------------------------
% small test network: R1: A <=> B, R2: B + C <=> D (KEGG IDs C1 ... C4)

function network = make_network()

network.actions     = {'R1'; 'R2'};
network.metabolites = {'A'; 'B'; 'C'; 'D'};
network.metabolite_KEGGID = {'C1'; 'C2'; 'C3'; 'C4'};
network.reaction_KEGGID   = {'K1'; 'K2'};
network.N = [-1 0; 1 -1; 0 -1; 0 1];


function t = make_table(quantity, reaction, formula, formula_kegg, value, attributes)

if ~exist('attributes', 'var'), attributes = struct; end
attributes.TableID   = 'Data';
attributes.TableType = 'Quantity';
t = sbtab_table_construct(attributes, ...
      {'QuantityType', 'Reaction', 'ReactionFormula', 'ReactionFormula:Identifiers:kegg.compound', 'Value', 'Min', 'Max'}, ...
      {quantity, reaction, formula, formula_kegg, value, repmat({'NaN'}, length(value), 1), repmat({'NaN'}, length(value), 1)});


% ------------------------------------------------------------------

function test_orientation_from_formulas(testCase)

network = make_network;
t = make_table({'rate of reaction'; 'rate of reaction'; 'rate of reaction'; 'rate of reaction'}, ...
               {'R1'; 'R1'; 'R2'; 'R2'}, ...
               {'A <=> B'; 'B <=> A'; ''; 'D <=> B + C'}, ...
               {''; ''; 'C2 + C3 <=> C4'; ''}, ...
               {'1'; '1'; '1'; '1'});
[orientation, ind] = sbtab_reaction_orientation(network, t);
verifyEqual(testCase, orientation, [1; -1; 1; -1]);
verifyEqual(testCase, ind, [1; 1; 2; 2]);


function test_orientation_from_table_attribute(testCase)

network = make_network;
t = make_table({'rate of reaction'}, {'R1'}, {''}, {''}, {'1'}, struct('ReactionOrientation', 'Model:test'));
verifyEqual(testCase, sbtab_reaction_orientation(network, t, struct('model_orientation', 'Model:test')), 1);
verifyTrue(testCase, isnan(sbtab_reaction_orientation(network, t, struct('model_orientation', 'Model:other'))));
% formulas have priority over the table attribute
t = make_table({'rate of reaction'}, {'R1'}, {'B <=> A'}, {''}, {'1'}, struct('ReactionOrientation', 'Model:test'));
verifyEqual(testCase, sbtab_reaction_orientation(network, t, struct('model_orientation', 'Model:test')), -1);


function test_matching_by_kegg_ids(testCase)

network = make_network;
t = make_table({'rate of reaction'}, {'X'}, {''}, {'C2 <=> C1'}, {'1'});
t = sbtab_table_set_column(t, 'Reaction:Identifiers:kegg.reaction', {'K1'});
[orientation, ind] = sbtab_reaction_orientation(network, t, struct('match_data_by', 'KeggId'));
verifyEqual(testCase, [orientation, ind], [-1, 1]);


function test_conversion_of_values(testCase)

network = make_network;
t = make_table({'rate of reaction'; 'equilibrium constant'; 'substrate catalytic rate constant'; 'Michaelis constant'; 'rate of reaction'}, ...
               {'R1'; 'R1'; 'R1'; 'R1'; 'R2'}, ...
               {'B <=> A'; 'B <=> A'; 'B <=> A'; 'B <=> A'; 'B + C <=> D'}, ...
               {''; ''; ''; ''; ''}, ...
               {'2'; '4'; '10'; '0.5'; '3'});
t = sbtab_table_set_column(t, 'Min', {'1'; '2'; 'NaN'; 'NaN'; 'NaN'});
t = sbtab_table_set_column(t, 'Max', {'3'; '8'; 'NaN'; 'NaN'; 'NaN'});
[t2, report] = sbtab_orient_data_table(network, t, struct('model_orientation', 'Model:test'));
verifyEqual(testCase, sbtab_table_get_column(t2, 'Value', 1), [-2; 0.25; 10; 0.5; 3], 'AbsTol', 1e-12);
verifyEqual(testCase, sbtab_table_get_column(t2, 'Min', 1), [-3; 0.125; nan; nan; nan], 'AbsTol', 1e-12);
verifyEqual(testCase, sbtab_table_get_column(t2, 'Max', 1), [-1; 0.5; nan; nan; nan], 'AbsTol', 1e-12);
q = sbtab_table_get_column(t2, 'QuantityType');
verifyEqual(testCase, q{3}, 'product catalytic rate constant');
f = sbtab_table_get_column(t2, 'ReactionFormula');
verifyEqual(testCase, f{1}, 'A <=> B');
verifyEqual(testCase, t2.attributes.ReactionOrientation, 'Model:test');
verifyEqual(testCase, numel(report.reversed_reactions), 3);   % the Michaelis constant does not change
verifyEmpty(testCase, report.unknown_orientation);


function test_unknown_orientation_is_reported(testCase)

network = make_network;
t = make_table({'rate of reaction'; 'concentration of enzyme'}, {'R1'; 'R1'}, {''; ''}, {''; ''}, {'2'; '1'});
[t2, report] = sbtab_orient_data_table(network, t, struct('model_orientation', 'Model:test'));
verifyEqual(testCase, report.unknown_orientation, {'R1'});   % only the flux row (enzyme levels do not depend on the orientation)
verifyEqual(testCase, sbtab_table_get_column(t2, 'Value', 1), [2; 1]);
verifyFalse(testCase, isfield(t2.attributes, 'ReactionOrientation'));


function test_formulas_of_network(testCase)

[f, fk] = network_reaction_formulas(make_network);
verifyEqual(testCase, f,  {'A <=> B'; 'B + C <=> D'});
verifyEqual(testCase, fk, {'C1 <=> C2'; 'C2 + C3 <=> C4'});


% ------------------------------------------------------------------
% orientation from reaction identifier columns with orientation (SBtab 1.1 and 1.2):
% data: !Reaction:Identifiers:kegg.reaction ["K1","orientation-reversed"]; model: network.reaction_KEGG_orientation

function t = make_identifier_table(entries)

t = sbtab_table_construct(struct('TableID', 'Data', 'TableType', 'Quantity'), ...
      {'QuantityType', 'Reaction', 'Reaction:Identifiers:kegg.reaction', 'Value'}, ...
      {repmat({'rate of reaction'}, length(entries), 1), {'R1'; 'R2'; 'R1'}, entries, {'2'; '3'; '4'}});


function test_orientation_from_identifiers(testCase)

network = make_network;
network.reaction_KEGG_orientation = [1; -1];   % R2 is reversed relative to KEGG reaction K2
t = make_identifier_table({'["K1","orientation-reversed"]'; '["K2","orientation-reversed"]'; 'K1'});
[orientation, ind, method] = sbtab_reaction_orientation(network, t);
verifyEqual(testCase, ind, [1; 2; 1]);
verifyEqual(testCase, orientation(1:2), [-1; 1]);
verifyEqual(testCase, orientation(3), 1);             % plain ID: orientation-equal
verifyEqual(testCase, method, {'identifier-kegg'; 'identifier-kegg'; 'identifier-kegg'});
% the database IDs must agree
t = make_identifier_table({'["K9","orientation-reversed"]'; '["K2","orientation-equal"]'; ''});
o = sbtab_reaction_orientation(network, t);
verifyTrue(testCase, isnan(o(1)));
% formulas have priority
t = make_identifier_table({'["K1","orientation-reversed"]'; ''; ''});
t = sbtab_table_set_column(t, 'ReactionFormula', {'A <=> B'; ''; ''});
o = sbtab_reaction_orientation(network, t);
verifyEqual(testCase, o(1), 1);


function test_orientation_from_identifiers_without_model_orientations(testCase)

network = make_network;                         % no field reaction_KEGG_orientation
t = make_identifier_table({'["K1","orientation-reversed"]'; '["K2","orientation-equal"]'; ''});
verifyTrue(testCase, all(isnan(sbtab_reaction_orientation(network, t))));
o = sbtab_reaction_orientation(network, t, struct('model_database_orientation', 'orientation-equal'));
verifyEqual(testCase, o(1:2), [-1; 1]);


function test_matching_by_kegg_ids_with_orientation(testCase)

network = make_network;
network.reaction_KEGG_orientation = [1; 1];
t = make_identifier_table({'["K2","orientation-reversed"]'; ''; ''});
t = sbtab_table_set_column(t, 'Reaction', {'X'; 'Y'; 'Z'});
[orientation, ind] = sbtab_reaction_orientation(network, t, struct('match_data_by', 'KeggId'));
verifyEqual(testCase, [orientation(1), ind(1)], [-1, 2]);


function test_conversion_flips_annotation_orientations(testCase)

network = make_network;
network.reaction_KEGG_orientation = [1; 1];
t = make_identifier_table({'["K1","orientation-reversed"]'; '["K2","orientation-equal"]'; ''});
t = sbtab_table_set_column(t, 'Reaction:MiriamAnnotation', ...
      {'[["bqbiol:is","urn:miriam:kegg.reaction:K1","orientation-reversed"]]'; ''; ''});
t2 = sbtab_orient_data_table(network, t);
verifyEqual(testCase, sbtab_table_get_column(t2, 'Value', 1), [-2; 3; 4]);
ids = sbtab_table_get_column(t2, 'Reaction:Identifiers:kegg.reaction');
verifyEqual(testCase, ids(:), {'K1'; '["K2","orientation-equal"]'; ''});   % (row 2 is not converted)
a = sbtab_table_get_column(t2, 'Reaction:MiriamAnnotation');
verifyEqual(testCase, a{1}, '[["bqbiol:is","urn:miriam:kegg.reaction:K1"]]');
% plain IDs (orientation-equal) become JSON strings with orientation-reversed
network.reaction_KEGG_orientation = [-1; 1];   % R1 is reversed relative to KEGG reaction K1
t = make_identifier_table({'K1'; ''; ''});
t2 = sbtab_orient_data_table(network, t);
verifyEqual(testCase, sbtab_table_get_column(t2, 'Value', 1), [-2; 3; 4]);
ids = sbtab_table_get_column(t2, 'Reaction:Identifiers:kegg.reaction');
verifyEqual(testCase, ids{1}, '["K1","orientation-reversed"]');


function test_network_reaction_identifier_orientations(testCase)

% network -> SBtab (column !ReactionIdentifiers:kegg.reaction) -> network
n = make_network;
network = network_construct(n.N, [1;1], [], n.metabolites, n.actions);
network.reaction_KEGGID = {'K1'; 'K2'};
network.reaction_KEGG_orientation = [1; -1];
document = network_to_sbtab(network);
entries = sbtab_table_get_column(document.tables.Reaction, 'ReactionIdentifiers:kegg.reaction');
verifyEqual(testCase, entries(:), {'K1'; '["K2","orientation-reversed"]'});
network2 = sbtab_to_network(document, struct('use_compound_table', 1, 'load_quantity_table', 0));
verifyEqual(testCase, column(network2.reaction_KEGGID), {'K1'; 'K2'});
verifyEqual(testCase, column(network2.reaction_KEGG_orientation), [1; -1]);


% ------------------------------------------------------------------
% orientation of model reactions relative to KEGG, from formulas and KEGG equations
% (mnt_reaction_kegg_orientation; KEGG R01015: C00118 <=> C00111, R01512: C00002 + C00197 <=> C00008 + C00236)

function network = make_tim_pgk_network()

% TIM written as DHAP -> GAP (reversed relative to KEGG R01015), with a plain KEGG ID;
% PGK written as in the E. coli CCM model: ADP + BPG -> ATP + 3PG (reversed relative to R01512)
network.actions     = {'TIM'; 'PGK'};
network.metabolites = {'DHAP'; 'GAP'; 'ADP'; 'BPG'; 'ATP'; 'PG3'};
network.metabolite_KEGGID = {'C00111'; 'C00118'; 'C00008'; 'C00236'; 'C00002'; 'C00197'};
network.reaction_KEGGID   = {'R01015'; 'R01512'};
network.N = [-1 0; 1 0; 0 -1; 0 -1; 0 1; 0 1];


function f = equation_file()

f = [tempname '.tsv'];
fid = fopen(f, 'w');
fprintf(fid, '!!SBtab TableID=''KeggReactionEquations'' TableType=''Reaction''\n!ID\t!Equation\nR01015\tC00118 <=> C00111\nR01512\tC00002 + C00197 <=> C00008 + C00236\n');
fclose(fid);


function test_kegg_orientation_from_formulas(testCase)

network = make_tim_pgk_network;
f = equation_file;
[o, method, info] = mnt_reaction_kegg_orientation(network, struct('kegg_equation_file', f));
verifyEqual(testCase, o, [-1; -1]);
verifyEqual(testCase, method, {'formula'; 'formula'});
verifyEqual(testCase, info.conflicts, [1; 2]);               % plain IDs claim orientation-equal
% stated orientations that agree with the formulas: no conflicts
network.reaction_KEGG_orientation = [-1; -1];
[~, ~, info] = mnt_reaction_kegg_orientation(network, struct('kegg_equation_file', f));
verifyEmpty(testCase, info.conflicts);
% without KEGG compound IDs: the stated orientation is used
network = rmfield(network, 'metabolite_KEGGID');
network.reaction_KEGG_orientation = [1; -1];
[o, method] = mnt_reaction_kegg_orientation(network, struct('kegg_equation_file', f));
verifyEqual(testCase, o, [1; -1]);
verifyEqual(testCase, method, {'annotation'; 'annotation'});
delete(f);


function test_kinetic_data_orient_by_kegg_ids(testCase)

% BRENDA-like data: kcat labels refer to the orientation of the KEGG reaction (plain IDs)
network = make_tim_pgk_network;
t = sbtab_table_construct(struct('TableID', 'Kinetic', 'TableType', 'Quantity'), ...
      {'QuantityType', 'Reaction:Identifiers:kegg.reaction', 'Compound:Identifiers:kegg.compound', 'Value'}, ...
      {{'substrate catalytic rate constant'; 'product catalytic rate constant'; 'substrate catalytic rate constant'; 'Michaelis constant'; 'equilibrium constant'}, ...
       {'R01015'; 'R01015'; '["R01015","orientation-reversed"]'; 'R01015'; 'R01512'}, ...
       {'C00118'; 'C00111'; 'C00111'; 'C00118'; ''}, {'1000'; '20'; '30'; '0.5'; '4'}});
t2 = kinetic_data_orient_by_kegg_ids(network, t);
q = sbtab_table_get_column(t2, 'QuantityType');
verifyEqual(testCase, q(:), {'product catalytic rate constant'; 'substrate catalytic rate constant'; ...
                             'substrate catalytic rate constant'; 'Michaelis constant'; 'equilibrium constant'});
v = sbtab_table_get_column(t2, 'Value', 1);
verifyEqual(testCase, v(4:5), [0.5; 0.25], 'AbsTol', 1e-12);   % KM unchanged, Keq inverted


function test_written_kegg_ids_keep_orientation(testCase)

% output files: KEGG reaction IDs of reversed model reactions are written with their orientation,
% so that reading the file again (KEGG matching) does not convert the values (bug fixed 2026-11-22)
network = make_tim_pgk_network;
network.reaction_KEGG_orientation = [-1; 1];
verifyEqual(testCase, mnt_reaction_kegg_identifiers(network), {'["R01015","orientation-reversed"]'; 'R01512'});
network.reaction_KEGG_orientation = [1; 1];
verifyEqual(testCase, mnt_reaction_kegg_identifiers(network), {'R01015'; 'R01512'});
% round trip: kinetic data written by kinetic_data_print are not converted when read again
network.reaction_KEGG_orientation = [-1; -1];
t = sbtab_table_construct(struct('TableID', 'Kinetic', 'TableType', 'Quantity'), ...
      {'QuantityType', 'Reaction', 'Reaction:Identifiers:kegg.reaction', 'Value'}, ...
      {{'substrate catalytic rate constant'; 'equilibrium constant'}, {'TIM'; 'PGK'}, ...
       mnt_reaction_kegg_identifiers(network), {'30'; '4'}});
[t2, report] = kinetic_data_orient_by_kegg_ids(rmfield(network, 'metabolite_KEGGID'), t);
verifyEmpty(testCase, report.reversed_reactions);
verifyEqual(testCase, sbtab_table_get_column(t2, 'Value', 1), [30; 4]);
