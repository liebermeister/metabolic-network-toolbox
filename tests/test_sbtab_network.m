% Tests for the conversion between SBtab and network structures (Metabolic Network Toolbox)

setup_test_path;
has_mnt = exist('network_construct','file') > 0;
if has_mnt
  N = [-1 0; 1 -1; 0 1];
  network = network_construct(N, [1;1], [1;3], {'A';'B';'C'}, {'R1';'R2'});
  network.kinetics = set_kinetics(network, 'cs');
end

%% network -> SBtab -> network
if has_mnt
  [~, d] = evalc('network_to_sbtab(network, struct(''c'',[1;0;2],''v'',[1;1]))');
  assert(all(ismember({'Reaction','Compound','MetaboliteConcentration','Flux'}, fieldnames(d.tables))));
  assert(~isfield(d.tables, 'Parameter'));
  assert(isequal(sbtab_table_get_column(d.tables.Compound,'IsConstant'), {'True';'False';'True'}));
  [~, network2] = evalc('sbtab_to_network(d)');
  assert(isequal(network2.metabolites, network.metabolites));
  assert(isequal(network2.actions, network.actions));
  assert(isequal(full(network2.N), N));
  assert(isequal(network2.external(:), [1;0;1]));
end

%% kinetic parameters are written only if requested
if has_mnt
  [~, d] = evalc('network_to_sbtab(network, struct(''modular_rate_law_table'',1))');
  assert(isfield(d.tables, 'Parameter'));
end

%% IDs starting with a digit: Parameter table IDs match the Reaction and Compound tables
if has_mnt
  netd = network_construct(N, [1;1], [1;3], {'3pg_c';'B';'C'}, {'3OAR100';'R2'});
  netd.kinetics = set_kinetics(netd, 'cs');
  netd.kinetics.KM(1, 1) = 0.5;
  [~, d] = evalc('network_to_sbtab(netd, struct(''modular_rate_law_table'', 1, ''adjust_metabolite_ids'', 0))');
  assert(ismember('3OAR100', sbtab_table_get_column(d.tables.Parameter, 'Reaction')));
  assert(~ismember('_3OAR100', sbtab_table_get_column(d.tables.Parameter, 'Reaction')));
  [~, netd2] = evalc('sbtab_to_network(d)');
  assert(isequal(netd2.actions, netd.actions) && abs(netd2.kinetics.KM(1, 1) - 0.5) < 1e-12);
  % older files with prefixed IDs in the Parameter table ('_3OAR100') are read as well
  t = d.tables.Parameter;
  r = sbtab_table_get_column(t, 'Reaction'); r = regexprep(r, '^(?=\d)', '_');
  c = sbtab_table_get_column(t, 'Compound'); c = regexprep(c, '^(?=\d)', '_');
  t = sbtab_table_set_column(t, 'Reaction', r); t = sbtab_table_set_column(t, 'Compound', c);
  d.tables.Parameter = t;
  [~, netd3] = evalc('sbtab_to_network(d)');
  assert(abs(netd3.kinetics.KM(1, 1) - 0.5) < 1e-12);
end

%% save and load network state
if has_mnt
  filename = tempname;
  evalc('sbtab_network_state_save(network, [1;0;2], [1;1], filename, [], struct(''verbose'',0))');
  [~, network3, c, v, dmu] = evalc('sbtab_network_state_load([filename ''.tsv''])');
  delete([filename '.tsv']);
  assert(isequal(c, [1;0;2]) && isequal(v, [1;1]) && isempty(dmu));
  assert(isequal(network3.actions, network.actions));
end

%% save and load network state with water: water stays in N, so that the forces match the file
if has_mnt
  Nw = [-1; 1; 1];   % A -> B + H2O
  netw = network_construct(Nw, [0], [1;1;1], {'A';'B';'h2o_c'}, {'R1'});
  netw.metabolite_names = {'A';'B';'H2O'};
  cw = [2; 1; 0.5]; vw = 1; dmuw = -3;
  filename = tempname;
  evalc('sbtab_network_state_save(netw, cw, vw, filename, dmuw, struct(''verbose'',0))');
  [~, netw2, cw2, ~, dmuw2] = evalc('sbtab_network_state_load([filename ''.tsv''])');
  delete([filename '.tsv']);
  assert(isequal(full(netw2.N), Nw));
  assert(abs(dmuw2 - dmuw) < 1e-9 && isequal(cw2, cw));
end

%% kinetic regulation: network -> SBtab (column KineticRegulation) -> network
if has_mnt
  network.regulation_matrix = sparse([0 0 1; -1 0 0]);
  [~, d] = evalc('network_to_sbtab(network)');
  assert(isequal(sbtab_table_get_column(d.tables.Reaction,'KineticRegulation'), {'+ C'; '- A'}));
  assert(~sbtab_table_has_column(d.tables.Reaction,'MetabolicRegulation'));
  [~, network4] = evalc('sbtab_to_network(d)');
  assert(isequal(full(network4.regulation_matrix), [0 0 1; -1 0 0]));
end

%% kinetic regulation: older column names and notations
if has_mnt
  columns = struct('ID', {{'R1';'R2'}}, 'ReactionFormula', {{'A <=> B';'B <=> C'}});
  for my_case = {{'KineticRegulation', {'+ C'; '- A'}}, {'MetabolicRegulation', {'+ C'; '- A'}}, ...
                 {'Regulator', {'+C'; '-A'}}}
    my_columns = columns;
    my_columns.(my_case{1}{1}) = my_case{1}{2};
    [~, network5] = evalc('network_build_from_sum_formulae([], [], my_columns)');
    assert(isequal(full(network5.regulation_matrix), [0 0 1; -1 0 0]));
  end
  % regulators with dual or unspecified effect are ignored (with a warning)
  my_columns = columns;
  my_columns.Regulator = {'+C|B'; '+- A'};
  [~, network6] = evalc('network_build_from_sum_formulae([], [], my_columns)');
  assert(isequal(full(network6.regulation_matrix), [0 0 1; 0 0 0]));
end

%% kinetic regulation: unknown compounds give an error
if has_mnt
  my_columns = struct('ID', {{'R1';'R2'}}, 'ReactionFormula', {{'A <=> B';'B <=> C'}}, ...
                      'KineticRegulation', {{'+ X'; ''}});
  try
    evalc('network_build_from_sum_formulae([], [], my_columns)');
    assert(false, 'no error for an unknown regulator');
  catch err
    assert(contains(err.message, 'Unknown compound(s) X'));
  end
end

%% kinetic regulation: Regulation table (TableID 'Regulation') added to column KineticRegulation
if has_mnt
  doc_text = @(reaction_extra, regulation) sprintf(['!!!SBtab Document=''reg'' SBtabVersion=''1.2''\n' ...
      '!!SBtab TableID=''Compound'' TableType=''Compound''\n!ID\nA\nB\nC\n\n' ...
      '!!SBtab TableID=''Reaction'' TableType=''Reaction''\n!ID\t!ReactionFormula%s\n%s\n\n%s'], ...
      reaction_extra{:}, regulation);
  cases = { ...
    % new columns; RegulationType, RegulationType:SBO and RegulatoryCoefficient
    {{sprintf('\t!KineticRegulation'), sprintf('R1\tA <=> B\t+ C\nR2\tB <=> C\t')}, ...
     sprintf(['!!SBtab TableID=''Regulation'' TableType=''Regulation''\n' ...
              '!ID\t!Regulator\t!Target\t!RegulationType\t!RegulationType:SBO\t!RegulatoryCoefficient\n' ...
              'Reg1\tA\tR2\tinhibition\tSBO:0000020\t-2\n']), [0 0 1; -1 0 0], 1}, ...
    % columns RegulatorType and TargetType (other types are skipped); NaN: unknown or dual
    {{'', sprintf('R1\tA <=> B\nR2\tB <=> C')}, ...
     sprintf(['!!SBtab TableID=''Regulation'' TableType=''Regulation''\n' ...
              '!ID\t!Regulator\t!Target\t!RegulatorType\t!TargetType\t!RegulatoryCoefficient\n' ...
              'Reg1\tC\tR1\tmetabolite\tenzyme\t1\nReg2\tA\tR2\tmetabolite\tenzyme\tNaN\n' ...
              'Reg3\tTF1\tR2\ttranscriptional regulator\tpromoter\t-1\n']), [0 0 1; 0 0 0], 0}, ...
    % sign from the SBO term or from the coefficient only
    {{'', sprintf('R1\tA <=> B\nR2\tB <=> C')}, ...
     sprintf(['!!SBtab TableID=''Regulation'' TableType=''Regulation''\n' ...
              '!TargetReaction\t!Regulator\t!RegulationType:SBO\t!RegulatoryCoefficient\n' ...
              'R1\tC\tSBO:0000459\t\nR2\tA\t\t-1\n']), [0 0 1; -1 0 0], 0}, ...
    % older files: TableID 'EnzymeRegulation', columns Reaction and Compound
    {{'', sprintf('R1\tA <=> B\nR2\tB <=> C')}, ...
     sprintf(['!!SBtab TableID=''EnzymeRegulation'' TableType=''Regulation''\n' ...
              '!RegulationType\t!Reaction\t!Compound\nactivation\tR1\tC\ninhibition\tR2\tA\n']), [0 0 1; -1 0 0], 0}};
  for it = 1:length(cases)
    my_case = cases{it};
    filename = [tempname '.tsv'];
    fid = fopen(filename,'w'); fprintf(fid, '%s', doc_text(my_case{1}, my_case{2})); fclose(fid);
    d = sbtab_document_load_from_one(filename);
    delete(filename);
    lastwarn('');
    [~, network7] = evalc('sbtab_to_network(d, struct(''load_quantity_table'',0))');
    assert(isequal(full(network7.regulation_matrix), my_case{3}), sprintf('case %d', it));
    if my_case{4}
      assert(contains(lastwarn, 'both in the Reaction column'), sprintf('case %d: no warning', it));
    end
  end
end

%% regulation formulae (columns KineticRegulation and ActivityCondition)
if has_mnt
  [s, c] = network_parse_regulation_formula('+ ADP - PEP +- ATP');
  assert(isequal(s, [1 -1 0]) && isequal(c, {'ADP';'PEP';'ATP'}));
  [s, c] = network_parse_regulation_formula('-PEP|+ADP');
  assert(isequal(s, [-1 1]) && isequal(c, {'PEP';'ADP'}));
  [s, c] = network_parse_regulation_formula('');
  assert(isempty(s) && isempty(c));
end

%% Regulator table with column ActivityCondition: SBtab -> network -> SBtab
if has_mnt
  text = sprintf(['!!!SBtab Document=''reg'' SBtabVersion=''1.1''\n' ...
      '!!SBtab TableID=''Compound'' TableType=''Compound''\n!ID\nA\nB\nC\n\n' ...
      '!!SBtab TableID=''Reaction'' TableType=''Reaction''\n!ID\t!ReactionFormula\nR1\tA <=> B\nR2\tB <=> C\n\n' ...
      '!!SBtab TableID=''Regulator'' TableType=''Regulator''\n!ID\t!ActivityCondition\nTF1\t+ A\nTF2\t- C + B\nTF3\t\n']);
  filename = [tempname '.tsv'];
  fid = fopen(filename,'w'); fprintf(fid, '%s', text); fclose(fid);
  d = sbtab_document_load_from_one(filename);
  delete(filename);
  [~, network8] = evalc('sbtab_to_network(d, struct(''load_quantity_table'',0))');
  assert(isequal(network8.regulators, {'TF1';'TF2';'TF3'}));
  assert(isequal(full(network8.regulator_activity_matrix), [1 0 0; 0 1 -1; 0 0 0]));
  [~, d2] = evalc('network_to_sbtab(network8)');
  assert(isfield(d2.tables, 'Regulator'));
  assert(isequal(sbtab_table_get_column(d2.tables.Regulator,'ActivityCondition'), {'+ A';'+ B - C';''}));
  % unknown compounds are ignored with a warning
  network9 = sbtab_regulator_table_to_network(network8, sbtab_table_construct(struct('TableID','Regulator','TableType','Regulator'), {'ID','ActivityCondition'}, {{'TF1'},{'+ X'}}));
  assert(nnz(network9.regulator_activity_matrix) == 0);
  assert(contains(lastwarn, 'unknown compound'));
end

%% biomass reactions: network.biomass_reactions <-> table attribute BiomassReactionID
if has_mnt
  networkB = network;
  networkB.biomass_reactions = {'R1'; 'R2'};
  [~, d] = evalc('network_to_sbtab(networkB)');
  assert(strcmp(d.tables.Reaction.attributes.BiomassReactionID, 'R1, R2'));
  [~, networkB2] = evalc('sbtab_to_network(d)');
  assert(isequal(networkB2.biomass_reactions, {'R1'; 'R2'}));
  % no attribute: empty field; via files (sbtab_network_state_save/_load)
  [~, d] = evalc('network_to_sbtab(network)');
  assert(~isfield(d.tables.Reaction.attributes, 'BiomassReactionID'));
  [~, networkB3] = evalc('sbtab_to_network(d)');
  assert(isempty(networkB3.biomass_reactions));
  filename = tempname;
  evalc('sbtab_network_state_save(networkB, [1;0;2], [1;1], filename, [], struct(''verbose'',0))');
  [~, networkB4] = evalc('sbtab_network_state_load([filename ''.tsv''])');
  delete([filename '.tsv']);
  assert(isequal(networkB4.biomass_reactions, {'R1'; 'R2'}));
  % network_biomass_reactions: field, or default names present in the network
  assert(isequal(network_biomass_reactions(networkB), {'R1'; 'R2'}));
  assert(isequal(network_biomass_reactions(network, {'R2', 'Biomass production'}), {'R2'}));
  assert(isempty(network_biomass_reactions(networkB3, {'R2'})));
end

%% non-enzymatic reactions: network.reaction_is_non_enzymatic <-> Reaction column IsNonEnzymatic
if has_mnt
  networkN = network;
  networkN.reaction_is_non_enzymatic = strcmp(network.actions(:), 'R2');
  [~, d] = evalc('network_to_sbtab(networkN)');
  assert(ismember('IsNonEnzymatic', d.tables.Reaction.column.column_names));
  [~, networkN2] = evalc('sbtab_to_network(d)');
  [reactions, is_ne] = network_non_enzymatic_reactions(networkN2);
  assert(isequal(reactions, {'R2'}) && isequal(is_ne(:)', strcmp(network.actions(:)', 'R2')));
  % subnetworks keep the flags of their reactions
  sub = network_choose(networkN2, 1:length(networkN2.metabolites), find(strcmp(networkN2.actions, 'R2')));
  assert(isequal(network_non_enzymatic_reactions(sub), {'R2'}));
  % no flags: no column, empty list
  [~, d] = evalc('network_to_sbtab(network)');
  assert(~ismember('IsNonEnzymatic', d.tables.Reaction.column.column_names));
  [~, networkN3] = evalc('sbtab_to_network(d)');
  assert(isempty(network_non_enzymatic_reactions(networkN3)));
  % biomass reactions are not non-enzymatic reactions
  networkN.biomass_reactions = {'R2'};
  [~, d] = evalc('network_to_sbtab(networkN)');
  lastwarn('');
  [~, networkN4] = evalc('sbtab_to_network(d)');
  assert(isempty(network_non_enzymatic_reactions(networkN4)) && contains(lastwarn, 'BiomassReactionID'));
end

%% metabolite data matched by BiGG ids (compartment notations may differ)
if has_mnt
  networkM = network;
  networkM.metabolite_BIGGID = {'glc__D_e'; 'g6p_c'; 'mal__L'};
  f = [tempname '.tsv'];
  fid = fopen(f, 'w');
  fprintf(fid, '!!SBtab TableID=''MetaboliteConcentration'' TableType=''Quantity'' Unit=''mM''\n');
  fprintf(fid, '!QuantityType\t!Compound:Identifiers:bigg.compound\t!Value\n');
  fprintf(fid, 'concentration\tg6p\t2\nconcentration\tglc__D[e]\t1\nconcentration\tmal\t3\nconcentration\txyz\t4\n');
  fclose(fid);
  opt = struct('columns_mean', {{'Value'}}, 'match_data_by', 'BiggId');
  [out, M, ids] = evalc('load_state_data_for_network(networkM, f, ''metabolite_concentration'', opt)');
  delete(f);
  assert(isequal(M.Mean(1:2), [1; 2]) && isnan(M.Mean(3)));
  assert(isequal(ids, networkM.metabolite_BIGGID));
  assert(contains(out, 'xyz') && contains(out, 'mal'));   % report: not found
end
