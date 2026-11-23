function sbtab_document = network_to_sbtab(network, options)

% NETWORK_TO_SBTAB Convert a network structure to SBtab
%
% sbtab_document = network_to_sbtab(network, options)
%
% Convert 'network' data structure into 'sbtab' data structure
% (for the opposite conversion, use function 'sbtab_to_network')
%
% If options.filename is given -> write output files:
%  [filename]_Reaction.tsv
%  [filename]_Compound.tsv
%  [filename]_Regulator.tsv (only if network.regulators is given)
%  [filename]_QuantityData.tsv (only if options.modular_rate_law_table==1)
%
% Options are given in the structure 'options' with fields:
%
% filename              : file name for saving the sbtab (extension is added automatically)
% only_reaction_table   : (default 0) produce only 'Reactions' table
% modular_rate_law_table: (default 0) produce table with modular rate law kinetic constants
%                         (only if network.kinetics is of type 'cs','ms','ds','rp', or 'numeric')
% modular_rate_law_kinetics: (default 0) write kinetics strings for modular rate law kinetics
% modular_rate_law_parameter_id: flag: include column with parameter ids?
% save_in_one_file      : flag for saving SBtab in one file (default = 1)
% c_min                 : minimal concentration vector to be saved
% c_max                 : maximal concentration vector to be saved
% c                     : concentration vector to be saved
% v                     : flux vector to be saved
% flux_unit             : unit of the fluxes in v (default 'mM/s'), stated in the attribute Unit of table Flux
% dmu                   : vector of reaction Gibbs free energies (kJ/mol) to be saved
% keq                   : vector of equilibrium constants to be saved (standard concentration 1 mM)
% standard_concentration: standard concentration ('1 mM' (default) or '1 M') for the equilibrium constants
%                         and standard chemical potentials in the output tables (converted from 1 mM, the
%                         standard concentration used in 'network' and in options.keq), declared in the
%                         table attribute StandardConcentration of the tables EquilibriumConstant, Parameter
%                         and ReactionGibbsFreeEnergy (reaction Gibbs free energies are not converted)
% document_name         : (for SBtab attribute Document)
% graphics_positions    : flag: add table with x and y coordinates
% adjust_metabolite_ids : flag: adjust IDs for SBML syntax; default = 1
%
% To convert sbtab -> network, use 'sbtab_to_network'
%
% See also: sbtab_to_network, network_sbml_export

try
  sbtab_version;
catch err
  error('The SBtab toolbox for matlab must be installed');
end

eval(default('options','struct'));
options_default = struct('filename',[],'only_reaction_table',0,'modular_rate_law_table',0,'use_sbml_ids',0,'verbose',1,'write_concentrations',1,'write_enzyme_concentrations',1,'save_in_one_file',1, 'modular_rate_law_kinetics', 0, 'modular_rate_law_parameter_id', 0, 'c', [], 'c_min', [], 'c_max', [], 'v', [], 'dmu', [], 'document_name','Model', 'graphics_positions', 1, 'omit_kegg_ids',0,'adjust_metabolite_ids', 1, 'keq',[], 'standard_concentration', '1 mM', 'flux_unit', 'mM/s');

options = join_struct(options_default,options);

if ~isfield(network,'kinetics')
  options.modular_rate_law_table    = 0;
  options.modular_rate_law_kinetics = 0;
elseif options.modular_rate_law_table
  if isfield(network.kinetics,'type')
    switch network.kinetics.type
      case {'cs','ms','ds','rp','numeric'}
      otherwise
        warning('Unknown rate law type');
        options.modular_rate_law_table = 0;
    end
  end
end

if isfield(network,'reaction_KEGGID')
  if isempty(network.reaction_KEGGID'),
    network = rmfield(network,'reaction_KEGGID');
  end
end

if isfield(network,'reaction_KEGGID')
  if sum(cellfun('length',network.reaction_KEGGID))==0
    network = rmfield(network,'reaction_KEGGID');
  end
end

if isfield(network,'metabolite_KEGGID')
  if isempty(network.metabolite_KEGGID)
    network = rmfield(network,'metabolite_KEGGID');
  end
end

if isfield(network,'metabolite_KEGGID')
  if sum(cellfun('length',network.metabolite_KEGGID))==0
    network = rmfield(network,'metabolite_KEGGID');
  end
end

if isfield(network,'reaction_BIGGID')
  if isempty(network.reaction_BIGGID'),
    network = rmfield(network,'reaction_BIGGID');
  end
end

if isfield(network,'reaction_BIGGID')
  if sum(cellfun('length',network.reaction_BIGGID))==0
    network = rmfield(network,'reaction_BIGGID');
  end
end

if isfield(network,'metabolite_BIGGID')
  if isempty(network.metabolite_BIGGID)
    network = rmfield(network,'metabolite_BIGGID');
  end
end

if isfield(network,'metabolite_BIGGID')
  if sum(cellfun('length',network.metabolite_BIGGID))==0
    network = rmfield(network,'metabolite_BIGGID');
  end
end

% if necessary, make metabolite + reaction names syntactically correct:

if options.adjust_metabolite_ids
  [network.metabolites,network.actions] = network_adjust_names_for_sbml_export(network.metabolites,network.actions);
end

network.formulae = network_print_formulae(network,network.actions,network.metabolites);

reaction_table_attributes = struct('TableID','Reaction','TableType','Reaction','TableName','Reaction');
% biomass reactions: table attribute BiomassReactionID (comma-separated list of reaction IDs)
if isfield(network, 'biomass_reactions') && ~isempty(network.biomass_reactions)
  reaction_table_attributes.BiomassReactionID = strjoin(cellstr(network.biomass_reactions), ', ');
end
reaction_table = sbtab_table_construct(reaction_table_attributes,{'ID','ReactionFormula'},{network.actions,network.formulae});

if isfield(network, 'reaction_names')
  reaction_table = sbtab_table_add_column(reaction_table,'Name', network.reaction_names);
else
  reaction_table = sbtab_table_add_column(reaction_table,'Name', network.actions);
end

if isfield(network, 'reaction_NameForPlots')
  reaction_table = sbtab_table_add_column(reaction_table,'NameForPlots', network.reaction_NameForPlots);
end

% KEGG and BiGG reaction IDs; if the orientations of the model reactions relative to the database
% reactions are known (fields reaction_KEGG_orientation, reaction_BIGG_orientation: +1, -1, NaN),
% they are written in columns !ReactionIdentifiers:<DataCollection> (JSON strings
% ["R01068","orientation-reversed"], plain IDs for orientation-equal; IDs with unknown orientation
% are also written as plain IDs and are therefore read as orientation-equal)

if isfield(network, 'reaction_KEGGID') && ~isfield(network, 'reaction_KEGG_orientation') && isfield(network, 'N')
  % orientations relative to KEGG not stated: computed from the reaction formulas and the KEGG
  % equations (mnt_reaction_kegg_orientation; reactions without a decision: unknown, written as
  % plain IDs)
  network.reaction_KEGG_orientation = mnt_reaction_kegg_orientation(network, struct('use_annotation', 0));
end

if isfield(network, 'reaction_KEGGID')
  if isfield(network, 'reaction_KEGG_orientation') && any(isfinite(network.reaction_KEGG_orientation))
    reaction_table = sbtab_table_add_column(reaction_table,'ReactionIdentifiers:kegg.reaction', ...
        sbtab_reaction_identifiers_format(column(network.reaction_KEGGID), column(network.reaction_KEGG_orientation)));
  else
    reaction_table = sbtab_table_add_column(reaction_table,'Identifiers:kegg.reaction', network.reaction_KEGGID);
  end
end

if isfield(network, 'reaction_BIGGID')
  if isfield(network, 'reaction_BIGG_orientation') && any(isfinite(network.reaction_BIGG_orientation))
    reaction_table = sbtab_table_add_column(reaction_table,'ReactionIdentifiers:bigg.reaction', ...
        sbtab_reaction_identifiers_format(column(network.reaction_BIGGID), column(network.reaction_BIGG_orientation)));
  else
    reaction_table = sbtab_table_add_column(reaction_table,'Identifiers:bigg.reaction', network.reaction_BIGGID);
  end
end

% non-enzymatic reactions (diffusion, spontaneous, pseudo reactions): Boolean column IsNonEnzymatic
% (written only if some reaction is flagged)
if isfield(network, 'reaction_is_non_enzymatic') && any(network.reaction_is_non_enzymatic)
  reaction_table = sbtab_table_add_column(reaction_table, 'IsNonEnzymatic', int_to_boolean(double(network.reaction_is_non_enzymatic(:))));
end

if isfield(network, 'reversible')
  reaction_table = sbtab_table_add_column(reaction_table,'IsReversible',int_to_boolean(network.reversible));
end

if isfield(network, 'genes')
  reaction_table = sbtab_table_add_column(reaction_table,'Gene',network.genes);
end

% compartment of reactions (optional field network.reaction_compartments, e.g. '' for transport reactions)
if isfield(network, 'reaction_compartments') && numel(network.reaction_compartments) == length(network.actions)
  reaction_table = sbtab_table_add_column(reaction_table,'Location',column(network.reaction_compartments));
end

[nm,nr] = size(network.N);

% kinetic regulation of enzymes (column KineticRegulation, e.g. '+ ADP - PEP'),
% written from network.regulation_matrix; without a regulation matrix, a column
% KineticRegulation (or MetabolicRegulation, Regulator) read from an SBtab file is kept
kinetic_regulation = {};
if isfield(network,'regulation_matrix') && norm(full(network.regulation_matrix))>0
  for it = 1:nr
    my_line = '';
    ind_pos = find(network.regulation_matrix(it,:)>0);
    ind_neg = find(network.regulation_matrix(it,:)<0);
    for itt = 1:length(ind_pos)
      my_line = [my_line '+ ' network.metabolites{ind_pos(itt)} ' '];
    end
    for itt = 1:length(ind_neg)
      my_line = [my_line '- ' network.metabolites{ind_neg(itt)} ' '];
    end
    if length(my_line) , my_line = my_line(1:end-1); end
    kinetic_regulation{it,1} = my_line;
  end
elseif ~isfield(network,'regulation_matrix') || nnz(network.regulation_matrix) == 0
  for my_column = {'KineticRegulation', 'MetabolicRegulation', 'Regulator'}
    if isfield(network, my_column{1}) && length(network.(my_column{1})) == nr
      kinetic_regulation = column(network.(my_column{1}));
      break
    end
  end
end

if isfield(network, 'TranscriptionalRegulation')
  reaction_table = sbtab_table_add_column(reaction_table,'TranscriptionalRegulation',network.TranscriptionalRegulation);
end

if isfield(network, 'EC')
  reaction_table = sbtab_table_add_column(reaction_table,'Enzyme:Identifiers:ec-code',network.EC);
end

if isfield(network, 'sbml_id_reaction')
  reaction_table = sbtab_table_add_column(reaction_table,'SBML:reaction:id',network.sbml_id_reaction);
end

if length(kinetic_regulation)
  reaction_table = sbtab_table_add_column(reaction_table,'KineticRegulation',kinetic_regulation);
end

if options.modular_rate_law_kinetics
  [my_kinetics_strings,my_kinetics_laws] = network_get_kinetics_strings(network);
  if length(my_kinetics_strings)
    if length(my_kinetics_laws)
      reaction_table = sbtab_table_add_column(reaction_table,'KineticLaw:Name',my_kinetics_laws);
    end
    reaction_table = sbtab_table_add_column(reaction_table,'KineticLaw:Formula',my_kinetics_strings);
  end
end

sbtab_document = sbtab_document_construct(struct('Document',options.document_name),{'Reaction'},{reaction_table});

if ~options.only_reaction_table

  compound_table = sbtab_table_construct(struct('TableID','Compound','TableType','Compound','TableName','Compound'),{'ID'},{network.metabolites});

  if isfield(network, 'metabolite_names')
    compound_table = sbtab_table_add_column(compound_table,'Name', network.metabolite_names);
  else
    compound_table = sbtab_table_add_column(compound_table,'Name', network.metabolites);
  end

  if isfield(network, 'metabolite_NameForPlots')
    compound_table = sbtab_table_add_column(compound_table,'NameForPlots', network.metabolite_NameForPlots);
  end

  if isfield(network, 'metabolite_KEGGID')
    compound_table = sbtab_table_add_column(compound_table,'Identifiers:kegg.compound',network.metabolite_KEGGID);
  end

  if isfield(network, 'metabolite_BIGGID')
    compound_table = sbtab_table_add_column(compound_table,'Identifiers:bigg.metabolite',network.metabolite_BIGGID);
  end

  if isfield(network, 'sbml_id_species')
    compound_table = sbtab_table_add_column(compound_table,'SBML:species:id',network.sbml_id_species);
  end

  compound_table = sbtab_table_add_column(compound_table,'IsConstant', int_to_boolean(network.external));

  % compartments (since 2026-11-17): column Location (from network.metabolite_compartments) and table
  % Compartment (columns ID, Size; from network.compartments, network.compartment_sizes)
  if isfield(network, 'metabolite_compartments') && numel(network.metabolite_compartments) == length(network.metabolites)
    compound_table = sbtab_table_add_column(compound_table,'Location', column(network.metabolite_compartments));
  end
  if isfield(network, 'metabolite_base_compounds') && numel(network.metabolite_base_compounds) == length(network.metabolites)
    compound_table = sbtab_table_add_column(compound_table,'BaseCompound', column(network.metabolite_base_compounds));
  end

  if isfield(network, 'is_cofactor')
    compound_table = sbtab_table_add_column(compound_table,'IsCofactor',network.is_cofactor);
  end

  if length(options.c)
    compound_table = sbtab_table_add_column(compound_table,'InitialConcentration',options.c);
  end

  sbtab_document = sbtab_document_add_table(sbtab_document,'Compound',compound_table);

  if isfield(network, 'compartments') && length(network.compartments)
    compartment_sizes = nan(length(network.compartments),1);
    if isfield(network, 'compartment_sizes') && numel(network.compartment_sizes) == length(network.compartments)
      compartment_sizes = column(network.compartment_sizes);
    end
    compartment_table = sbtab_table_construct(struct('TableID','Compartment','TableType','Compartment','TableName','Compartment'), ...
                                              {'ID','Size'}, {column(network.compartments), compartment_sizes});
    % optional columns (since 2026-11-22)
    optional_columns = {'compartment_size_unit', 'Unit'; 'compartment_pH', 'pH'; 'compartment_ionic_strength', 'IonicStrength'; ...
                        'compartment_pMg', 'pMg'; 'compartment_electric_potential', 'ElectricPotential'};
    for it = 1:size(optional_columns, 1)
      if isfield(network, optional_columns{it,1}) && numel(network.(optional_columns{it,1})) == length(network.compartments)
        compartment_table = sbtab_table_add_column(compartment_table, optional_columns{it,2}, column(network.(optional_columns{it,1})));
      end
    end
    sbtab_document = sbtab_document_add_table(sbtab_document,'Compartment',compartment_table);
  end

  % pooled compounds (table Pool; since 2026-11-22)
  if isfield(network, 'metabolite_pools') && ~isempty(network.metabolite_pools)
    pool_members = cellfun(@(m) strjoin(cellstr(m(:)'), ' + '), network.metabolite_pools(:,2), 'UniformOutput', false);
    pool_weighting = repmat({'amount'}, size(network.metabolite_pools, 1), 1);
    if isfield(network, 'metabolite_pool_weighting'), pool_weighting = column(network.metabolite_pool_weighting); end
    pool_table = sbtab_table_construct(struct('TableID','Pool','TableType','Pool','TableName','Pool'), ...
                                       {'ID','Members','Weighting'}, {column(network.metabolite_pools(:,1)), pool_members, pool_weighting});
    sbtab_document = sbtab_document_add_table(sbtab_document,'Pool',pool_table);
  end

  % reference volume (document attribute ReferenceVolume; since 2026-11-22)
  if isfield(network, 'reference_volume') && ~isempty(network.reference_volume)
    sbtab_document.attributes.ReferenceVolume = network.reference_volume;
  end

  % Regulator table (regulators of gene expression; column ActivityCondition, e.g. '+ FBP'),
  % written from network.regulator_activity_matrix or, without this matrix, from
  % network.regulator_activity_condition (see sbtab_regulator_table_to_network)
  if isfield(network,'regulators') && length(network.regulators)
    regulator_table = sbtab_table_construct(struct('TableID','Regulator','TableType','Regulator','TableName','Regulator'),{'ID'},{column(network.regulators)});
    activity_condition = {};
    if isfield(network,'regulator_activity_matrix') && nnz(network.regulator_activity_matrix)
      for it = 1:length(network.regulators)
        my_line = '';
        ind_pos = find(network.regulator_activity_matrix(it,:)>0);
        ind_neg = find(network.regulator_activity_matrix(it,:)<0);
        for itt = 1:length(ind_pos)
          my_line = [my_line '+ ' network.metabolites{ind_pos(itt)} ' '];
        end
        for itt = 1:length(ind_neg)
          my_line = [my_line '- ' network.metabolites{ind_neg(itt)} ' '];
        end
        activity_condition{it,1} = strtrim(my_line);
      end
    elseif isfield(network,'regulator_activity_condition')
      activity_condition = column(network.regulator_activity_condition);
    end
    if length(activity_condition)
      regulator_table = sbtab_table_add_column(regulator_table,'ActivityCondition',activity_condition);
    end
    sbtab_document = sbtab_document_add_table(sbtab_document,'Regulator',regulator_table);
  end
end

if options.graphics_positions
  if isfield(network,'graphics_par')
    %% beim einlesen: network = netgraph_read_positions(network, table_positions)
    [names, positions] = netgraph_print_positions(network);
    position_table = sbtab_table_construct(struct('TableID','Position','TableType','Position','TableName','Network layout'),{'Element','Position:x','Position:y'},{names,positions(1,:)',positions(2,:)'});
    sbtab_document = sbtab_document_add_table(sbtab_document,'Position',position_table);
  end
end

if options.modular_rate_law_table
  switch network.kinetics.type
    case 'numeric'
      quantity_table = numeric_to_sbtab(network,options);
    otherwise
      quantity_table = modular_rate_law_to_sbtab(network,[],struct('use_sbml_ids',options.use_sbml_ids,'adjust_ids',options.adjust_metabolite_ids,'write_concentrations',options.write_concentrations,'write_enzyme_concentrations',options.write_enzyme_concentrations,'document_name',options.document_name,'modular_rate_law_parameter_id',options.modular_rate_law_parameter_id,'flag_minimal_output',0,'omit_kegg_ids',options.omit_kegg_ids,'standard_concentration',options.standard_concentration));
  end
  sbtab_document = sbtab_document_add_table(sbtab_document,'Parameter',quantity_table);
end

if length(options.c)
  concentration_table = sbtab_table_construct(struct('TableID','MetaboliteConcentration','TableType','Quantity','TableName','Metabolite concentration','Unit','mM'),{'QuantityType','Metabolite','Value'},{repmat({'concentration'},length(options.c),1),network.metabolites,options.c,});
  sbtab_document = sbtab_document_add_table(sbtab_document,'MetaboliteConcentration',concentration_table);
end

if length(options.c_min)
  concentration_constraint_table = sbtab_table_construct(struct('TableID','ConcentrationConstraint','TableType','Quantity','TableName','Metabolite concentration constraints','Unit','mM'),{'QuantityType','Compound','Min','Max'},{repmat({'concentration'},length(options.c_min),1),network.metabolites,options.c_min,options.c_max});
  sbtab_document = sbtab_document_add_table(sbtab_document,'ConcentrationConstraint',concentration_constraint_table);
end

if length(options.v)
  flux_table = sbtab_table_construct(struct('TableID','Flux','TableType','Quantity','TableName','Metabolic flux','Unit',options.flux_unit),{'QuantityType','Reaction','Value'},{repmat({'rate of reaction'},length(options.v),1),network.actions,options.v,});
  sbtab_document = sbtab_document_add_table(sbtab_document,'Flux',flux_table);
end

[~, standard_concentration_label] = standard_concentration_in_mM(options.standard_concentration);

if length(options.dmu)
  delta_g_table = sbtab_table_construct(struct('TableID','ReactionGibbsFreeEnergy','TableType','Quantity','TableName','Reaction Gibbs free Energy','Unit','kJ/mol','StandardConcentration',standard_concentration_label),{'QuantityType','Reaction','Value'},{repmat({'Gibbs free energy of reaction'},length(options.dmu),1),network.actions,options.dmu,});
  sbtab_document = sbtab_document_add_table(sbtab_document,'ReactionGibbsFreeEnergy',delta_g_table);
end

if length(options.keq)
  keq_out = standard_concentration_convert(column(options.keq), 'Keq', network, '1 mM', options.standard_concentration);
  keq_table = sbtab_table_construct(struct('TableID','EquilibriumConstant','TableType','Quantity','TableName','Equilibrium constant','Unit','dimensionless','StandardConcentration',standard_concentration_label),{'QuantityType','Reaction','Value'},{repmat({'equilibrium constant'},length(keq_out),1),network.actions,keq_out,});
  sbtab_document = sbtab_document_add_table(sbtab_document,'EquilibriumConstant',keq_table);
end

if ~isempty(options.filename)
  switch options.save_in_one_file
    case 0, sbtab_document_save(sbtab_document,options.filename,0,options.verbose);
    case 1
      if ~endsWith(options.filename,'.tsv')
        options.filename = [options.filename, '.tsv'];
      end
      sbtab_document_save_to_one(sbtab_document,options.filename );
  end
end
