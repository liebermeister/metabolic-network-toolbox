function kinetic_data = kinetic_data_load(data_quantities, parameter_prior, network, data_file, options)

% KINETIC_DATA_LOAD Read kinetic data from an SBtab file and map them to a network
%
% kinetic_data = kinetic_data_load(data_quantities, parameter_prior, network, data_file, options)
%
% Read biochemical (kinetic or thermodynamic) data from SBtab file and map them to network model
%
% Data are read from file 'data_file'
%  - 'data_file' can also be an SBtab table object, or an SBtab document object (table chosen
%    by options.table_id, otherwise the first table of type 'Quantity')
%  - if no filename is provided, an empty data structure is generated)
%  - if 'data_file' contains a list of files (or SBtab objects), they are all used
%
% Output:
%   Data structure 'kinetic_data' of kinetic quantities (to be used in a model)
%   It contains a field for every quantity type listed in 'data_quantities'
%
% Options
%   options.use_sbml_ids
%   options.use_kegg_ids
%   options.flag_invent_std
%   options.verbose
%   options.filter_column
%   options.filter_entry
%   options.reaction_column_name
%   options.compound_column_name
%   options.use_python_version_defaults
%   options.expected_unit
%   options.enforce_ranges
%                    clip data values to the bounds of the prior table. Keq, dmu0 and mu0 are clipped
%                    after their conversion to 1 mM, against the prior bounds converted from the
%                    standard concentration of the prior table to 1 mM (reaction by reaction)
%   options.table_id (optional, table ID if the input file contains several tables)
%   options.orient_reactions (default 1)
%                    convert data matched by KEGG reaction IDs to the orientation of the model
%                    reactions (0: no conversion, as before 2026-11-21; only to reproduce old results)
%   options.repeated_values_mean (default 'geometric')
%                    how repeated values for the same model element (several rows in a data table)
%                    are combined: 'geometric' (multiplicative quantities, e.g. kcat, KM, Keq, by the
%                    geometric mean of their medians, i.e. the mean of ln values, with the mean of the
%                    std of ln values; additive quantities by the arithmetic mean) or 'arithmetic'
%                    (all quantities by the arithmetic mean of their medians, means and stds, as before
%                    2026-11-22; only to reproduce old results). Values from different data files are
%                    not combined: a later file overrides an earlier one.
%
% Reaction orientations (SBtab 1.1 and 1.2): if data are matched to the model by KEGG reaction IDs
% (options.use_kegg_ids), the data refer to the orientation stated in their reaction identifiers
% (column !Reaction:Identifiers:kegg.reaction: a plain ID such as R01015 means the orientation of
% the KEGG reaction, ["R01015","orientation-reversed"] the reverse reaction). The orientation of
% each model reaction relative to its KEGG reaction is computed from its formula and the KEGG
% equation (mnt_reaction_kegg_orientation; if the formula does not decide: the stated orientation
% in the model, plain IDs meaning orientation-equal). If the two orientations differ, the data item
% is converted (sbtab_orient_data_table, table quantity_orientation_dependence.tsv): forward and
% reverse catalytic rate constants are exchanged, equilibrium constants inverted, Gibbs free
% energies of reaction change their sign; Michaelis, activation and inhibition constants do not
% change. Data matched by model reaction IDs (!Reaction, SBML IDs) refer to the model orientation
% and are not converted.
%
% Standard concentration: a data table that contains equilibrium constants, standard chemical
% potentials or standard Gibbs free energies of reaction must declare its standard concentration
% (table attribute StandardConcentration='1M' or '1mM'); otherwise, an error is raised. The values
% are converted to 1 mM, the standard concentration that kinetic_data always uses.
%
%   The default values of the options are read from the SBtab Config file 'data-mapping_Config.tsv'
%   (in the same folder as this function; TableID 'ConfigureDataMapping'). To change the defaults, edit this file.
%
% Other functions for kinetic data structure:
%   Display data values:             pb_kinetic_data_show.m
%   Save data to file  :             kinetic_data_save.m
%   Insert bounds and pseudo values: kinetic_data_complete.m
%   Select data for a submodel:      kinetic_data_subselect.m
%
% See also: kinetic_data_save, kinetic_data_complete

% values are NOT averaged but OVERWRITTEN!
% fill in values from "kinetic_data_table"
% take logarithms where necessary

if ~exist('sbtab_version','file'), error('For this function, the SBtab toolbox must be installed'); end

eval(default('data_quantities', '[]', 'parameter_prior','[]', 'data_file', '[]', 'options','struct'));

% default options from the SBtab Config file 'data-mapping_Config.tsv' (in the same folder as this function)
options_default = load_config_table(fullfile(fileparts(mfilename('fullpath')), 'data-mapping_Config.tsv'));

options = join_struct(options_default,options);
if ~isfield(options, 'orient_reactions') || isempty(options.orient_reactions), options.orient_reactions = 1; end
if ~isfield(options, 'repeated_values_mean') || isempty(options.repeated_values_mean), options.repeated_values_mean = 'geometric'; end
if ~ismember(options.repeated_values_mean, {'geometric','arithmetic'})
  error('options.repeated_values_mean must be ''geometric'' or ''arithmetic''');
end

verbose = options.verbose;

if isempty(parameter_prior)
  parameter_prior = parameter_balancing_prior;
end

if isempty(data_quantities)
  data_quantities = {'standard Gibbs free energy of reaction', ...
                     'standard chemical potential',...
                     'Michaelis constant',...
                     'activation constant', ...
                     'inhibitory constant',...
                     'equilibrium constant', ...
                     'substrate catalytic rate constant', ...
                     'product catalytic rate constant'};
end

flag_construct_empty_data_structure = 0;

if isempty(data_file)
  if verbose
    display('o No data file provided. Creating empty data structure');
  end
  flag_construct_empty_data_structure = 1;
  verbose = 0;
  data_file       = [];
elseif ischar(data_file)
  if verbose
    display(sprintf('o Collecting data from file %s', data_file));
  end
end


% ------------------------------------------
% if several data files are given, use all of them

if iscell(data_file)

  %% several files; read them one after the other;
  %% each time information from previous files is overridden

  if isempty(options.reaction_column_name), options.reaction_column_name = repmat({[]},length(data_file),1); end
  if isempty(options.compound_column_name), options.compound_column_name = repmat({[]},length(data_file),1); end
  if prod(size(options.use_kegg_ids))==1,   options.use_kegg_ids = options.use_kegg_ids * ones(length(data_file),1); end

  my_opt = options;
  if ischar(options.reaction_column_name)
    my_opt.reaction_column_name = options.reaction_column_name;
  else
    my_opt.reaction_column_name = options.reaction_column_name{1};
  end
  my_opt.compound_column_name = options.compound_column_name{1};
  my_opt.table_id = options.table_id;
  kinetic_data = kinetic_data_load(data_quantities, parameter_prior, network, data_file{1}, my_opt);
  fn = fieldnames(kinetic_data);

  for it = 2:length(data_file)
    my_opt = options;
    my_opt.use_kegg_ids = options.use_kegg_ids(2);
    if ischar(options.reaction_column_name)
      my_opt.reaction_column_name = options.reaction_column_name;
    else
      my_opt.reaction_column_name = options.reaction_column_name{1};
    end
    my_opt.compound_column_name = options.compound_column_name{it};
    my_kinetic_data = kinetic_data_load(data_quantities, parameter_prior, network, data_file{it}, my_opt);
    for it2 = 1:length(fn)
      ii = isfinite(my_kinetic_data.(fn{it2}).median);
      kinetic_data.(fn{it2}).median(ii) = my_kinetic_data.(fn{it2}).median(ii);
      ii = isfinite(my_kinetic_data.(fn{it2}).mean);
      kinetic_data.(fn{it2}).mean(ii) = my_kinetic_data.(fn{it2}).mean(ii);
      ii = isfinite(my_kinetic_data.(fn{it2}).std);
      kinetic_data.(fn{it2}).std(ii) = my_kinetic_data.(fn{it2}).std(ii);
      ii = isfinite(my_kinetic_data.(fn{it2}).lower);
      kinetic_data.(fn{it2}).lower(ii) = my_kinetic_data.(fn{it2}).lower(ii);
      ii = isfinite(my_kinetic_data.(fn{it2}).upper);
      kinetic_data.(fn{it2}).upper(ii) = my_kinetic_data.(fn{it2}).upper(ii);

      if isfield(my_kinetic_data.(fn{it2}),'mean_ln')
        ii = isfinite(my_kinetic_data.(fn{it2}).mean_ln);
        kinetic_data.(fn{it2}).mean_ln(ii) = my_kinetic_data.(fn{it2}).mean_ln(ii);

        ii = isfinite(my_kinetic_data.(fn{it2}).std_ln);
        kinetic_data.(fn{it2}).std_ln(ii) = my_kinetic_data.(fn{it2}).std_ln(ii);

        ii = isfinite(my_kinetic_data.(fn{it2}).lower_ln);
        kinetic_data.(fn{it2}).lower_ln(ii) = my_kinetic_data.(fn{it2}).lower_ln(ii);

        ii = isfinite(my_kinetic_data.(fn{it2}).upper);
        kinetic_data.(fn{it2}).upper_ln(ii) = my_kinetic_data.(fn{it2}).upper_ln(ii);
      end
    end
  end
  return
end


% ------------------------------------------
% if filter criterion is given, put the rows that meet this criterion
% at the end, such that they will be used!

if length(data_file)
  if ischar(data_file)
    kinetic_data_sbtab = sbtab_table_load(data_file,[],[],options.table_id);
  else
    %% SBtab table object, or SBtab document object (table selected by options.table_id,
    %% otherwise the first table of type 'Quantity')
    [kinetic_data_sbtab, data_file] = sbtab_table_from_input(data_file, options.table_id, 'Quantity');
  end
  % reaction orientations: data matched by KEGG reaction IDs are converted to the orientation of the
  % model reactions (see kinetic_data_orient_by_kegg_ids below)
  if options.orient_reactions && options.use_kegg_ids(1) && ~isempty(network)
    kinetic_data_sbtab = kinetic_data_orient_by_kegg_ids(network, kinetic_data_sbtab, data_file, verbose);
  end
  kinetic_data_table = sbtab_table_get_all_columns(kinetic_data_sbtab);
  % reaction identifier columns may contain JSON strings ["R01068","orientation-reversed"]: use the IDs
  if isfield(kinetic_data_table,'Reaction_Identifiers_kegg_reaction')
    kinetic_data_table.Reaction_Identifiers_kegg_reaction = sbtab_reaction_identifiers_parse(kinetic_data_table.Reaction_Identifiers_kegg_reaction);
  end

  ll = find(strcmp('forward catalytic rate constant',kinetic_data_table.QuantityType));
  kinetic_data_table.QuantityType(ll) = repmat({'substrate catalytic rate constant'},length(ll),1);
  ll = find(strcmp('reverse catalytic rate constant',kinetic_data_table.QuantityType));
  kinetic_data_table.QuantityType(ll) = repmat({'product catalytic rate constant'},length(ll),1);

  if ~isfield(kinetic_data_table,'Unit')
    error(sprintf('Column "Unit" missing in data file %s',data_file));
  end
  if isfield(kinetic_data_table,'Scale')
    bad = setdiff(unique(lower(strtrim(kinetic_data_table.Scale))), {'','lin','linear'});
    if length(bad), error('Data file %s: logarithmic values (Scale %s) are not supported; please give linear values', data_file, strjoin(column(bad)',', ')); end
  end
  if length(options.filter_column)
    if isfield(kinetic_data_table,options.filter_column)
      if verbose
        display(sprintf('File %s:\n  Preferring entries marked as %s in column %s', data_file, options.filter_entry, options.filter_column));
      end
      ind_good_entries = find(strcmp(kinetic_data_table.(options.filter_column),options.filter_entry));
      ind_bad_entries  = find(strcmp(kinetic_data_table.(options.filter_column),options.filter_entry)==0);
      my_fn = fieldnames(kinetic_data_table);
      for it = 1:length(my_fn)
        kinetic_data_table.(my_fn{it}) = kinetic_data_table.(my_fn{it})([ind_bad_entries; ind_good_entries]);
      end
    end
  else
    if length(options.filter_column)
      if verbose
        display(sprintf('No column %s found in file %s - no preference for entries', options.filter_column, data_file));
      end
    end
  end
else
  % create empty table
  kinetic_data_table = struct('QuantityType',[],'Compound_SBML_species_id',[]);
  kinetic_data_sbtab = [];
end


% ------------------------------------------
% choose reaction and compound ID columns to use

kegg_ids_found  = isfield(kinetic_data_table,'Reaction_Identifiers_kegg_reaction') + isfield(kinetic_data_table,'Compound_Identifiers_kegg_compound');
sbml_ids_found  = isfield(kinetic_data_table,'Reaction_SBML_reaction_id') + isfield(kinetic_data_table,'Compound_SBML_species_id');
sbtab_ids_found = isfield(kinetic_data_table,'Reaction') + isfield(kinetic_data_table,'Compound');

use_IDs = 'none';
if sbtab_ids_found;
  use_IDs = 'sbtab';
end
if options.use_sbml_ids
  if sbml_ids_found;
    use_IDs = 'sbml';
  else
    if verbose
      display(sprintf('- (kinetic_data_load.m): No SBML IDs found in data file', data_file));
    end
  end
end
if options.use_kegg_ids
  if kegg_ids_found
    use_IDs = 'kegg';
  else
    if verbose
      display(sprintf('- (kinetic_data_load.m): No KEGG IDs found in data file', data_file));
    end
  end
end

if strcmp(use_IDs,'none')
  if sbml_ids_found
    use_IDs = 'sbml';
  end
  if sbtab_ids_found
    use_IDs = 'sbtab';
  end
end

if strcmp(use_IDs,'none')
  error('I don not know what ID columns to use');
end

switch use_IDs
  case 'kegg'
    if ~kegg_ids_found
      options.use_kegg_ids = 0;
    end
  case 'sbml'
    if ~sbml_ids_found
      if verbose
        display(sprintf('- (kinetic_data_load.m): No SBML IDs found in data file %s; trying to use SBtab IDs instead', data_file));
      end
      options.use_sbml_ids = 0;
      use_sbtab_ids = 1;
    end
  case 'sbtab'
    if ~sbtab_ids_found
      if verbose
        display(sprintf('- (kinetic_data_load.m): No SBML IDs found in data file %s; trying to use SBML IDs instead', data_file));
      end
      options.use_sbml_ids = 1;
    end
end

%if isempty(options.reaction_column_name),
switch use_IDs
  case 'kegg'
    options.reaction_column_name = 'Reaction_Identifiers_kegg_reaction';
  case 'sbml'
    options.reaction_column_name = 'Reaction_SBML_reaction_id';
  case 'sbtab'
    options.reaction_column_name = 'Reaction';
end
%end

%if isempty(options.compound_column_name),
switch use_IDs
  case 'kegg'
    options.compound_column_name = 'Compound_Identifiers_kegg_compound';
  case 'sbml'
    options.compound_column_name = 'Compound_SBML_species_id';
  case 'sbtab'
    options.compound_column_name = 'Compound';
end
%end

% ------------------------------------------

if options.use_sbml_ids * isfield(network,'sbml_id_species')
  metabolites = network.sbml_id_species;
else
  metabolites = network.metabolites;
end

if options.use_sbml_ids * isfield(network,'sbml_id_reaction')
  reactions   = network.sbml_id_reaction;
else
  reactions   = network.actions;
end


% ------------------------------------------

if options.use_kegg_ids

  if ~isfield(network,'metabolite_KEGGID')
    if isfield(network,'Identifiers_kegg_compound')
      network.metabolite_KEGGID = network.Identifiers_kegg_compound;
    end
  end

  if ~isfield(network,'reaction_KEGGID')
    if isfield(network,'Identifiers_kegg_reaction')
      network.reaction_KEGGID = network.Identifiers_kegg_reaction;
    end
  end

  if ~isfield(network,'metabolite_KEGGID')
    if verbose, display('- (kinetic_data_load.m): Metabolite KEGG IDs missing in network'); end
  elseif ~isfield(kinetic_data_table,options.compound_column_name)
    if verbose, display(sprintf('- (kinetic_data_load.m): No compound KEGG IDs found')); end
  else
    metabolites = network.metabolite_KEGGID;
  end

  if ~isfield(network,'reaction_KEGGID')
    if verbose, display('- (kinetic_data_load.m): Reaction KEGG IDs missing in network'); end
  elseif ~isfield(kinetic_data_table,options.reaction_column_name)
    if verbose, display(sprintf('- (kinetic_data_load.m): No reaction KEGG IDs found')); end
  else
    reactions = network.reaction_KEGGID;
  end

end

% ------------------------------------------

[nm,nr] = size(network.N);

kinetic_data = struct;

for it = 1:length(data_quantities)
  flag_mean_is_given      = 0;
  ind                     = find(strcmp(data_quantities{it},parameter_prior.QuantityType));
  if isempty(ind)
    error(sprintf('Unknown quantity "%s"',data_quantities{it}));
  end
  symbol                  = parameter_prior.Symbol{ind};
  quantitytype            = parameter_prior.QuantityType{ind};
  scaling                 = parameter_prior.MathematicalType{ind};
  related_element         = parameter_prior.BiologicalElement{ind};
  default_unit            = parameter_prior.Unit{ind};
  if length(options.expected_unit)
    default_unit = options.expected_unit;
  elseif ~any(strcmp(strrep(default_unit,' ',''), {'mM','mM/s','1/s','kJ/mol','dimensionless','Da'}))
    % the prior table must use the units of MNT (since 2026-11-28)
    error('Prior table: unit ''%s'' of "%s" is not one of the units used in MNT (mM, mM/s, 1/s, kJ/mol, dimensionless, Da)', default_unit, quantitytype);
  end
  errstd      = cell_string2num(parameter_prior.DataStd(ind));
  errgeomstd  = cell_string2num(parameter_prior.DataGeometricStd(ind));
  allowed_min = eval(parameter_prior.LowerBound{ind});
  allowed_max = eval(parameter_prior.UpperBound{ind});

  % construct empty vectors/matrices

  require_compound_id = 0;
  require_reaction_id = 0;

  switch parameter_prior.BiologicalElement{ind}
    case 'Species',          ss = [nm,1];   require_compound_id=1;
    case 'Reaction',         ss = [nr,1];   require_reaction_id=1;
    case 'Reaction/Species', ss = [nr,nm];  require_compound_id=1; require_reaction_id=1;
    case 'None',             ss = [1];
  end

  if verbose
    if ~isempty(data_file)
      if require_compound_id
        if ~isfield(kinetic_data_table,options.compound_column_name)
          warning(sprintf('No compound ID column %s found in data file %s',options.compound_column_name, data_file));
        end
      end
      if require_reaction_id
        if ~isfield(kinetic_data_table,options.reaction_column_name)
          warning(sprintf('No reaction ID column %s found in data file %s',options.reaction_column_name, data_file));
        end
      end
    end
  end

  %% extract relevant kinetic data

  %kinetic_data_table.QuantityType
  ind = find(strcmp(kinetic_data_table.QuantityType,data_quantities{it}));

  unit_factor = ones(length(ind),1);
  if ~isempty(data_file)
    %% units: values are converted to the unit of the prior table (e.g. M, uM -> mM; 1/min -> 1/s;
    %% J/mol -> kJ/mol; see quantity_unit_factor); units that cannot be converted give an error
    %% (since 2026-11-28; before, such values were ignored with a warning)
    my_units = column(strrep(kinetic_data_table.Unit(ind), ' ', ''));
    file_name = '';
    if ischar(data_file), file_name = [', file ' data_file]; end
    for iu = 1:length(ind)
      unit_factor(iu) = quantity_unit_factor(my_units{iu}, default_unit, sprintf('"%s" value in row %d%s', quantitytype, ind(iu), file_name));
    end
    if any(unit_factor ~= 1)
      display(sprintf('- (kinetic_data_load.m): converting %d "%s" values to %s (units found: %s)', sum(unit_factor ~= 1), quantitytype, default_unit, strjoin(unique(my_units(unit_factor ~= 1))', ', ')));
    end
  end

  my_median  = nan * ones(length(ind),1);
  my_mean    = nan * ones(length(ind),1);
  my_std     = nan * ones(length(ind),1);
  my_mean_ln = nan * ones(length(ind),1);
  my_std_ln  = nan * ones(length(ind),1);
  my_lower   = nan * ones(length(ind),1);
  my_upper   = nan * ones(length(ind),1);

  flag_mean_is_given = 0;

  if isfield(kinetic_data_table,'Median')
    my_median = cell_string2num(kinetic_data_table.Median(ind));
  elseif isfield(kinetic_data_table,'Value')
    my_median = cell_string2num(kinetic_data_table.Value(ind));
  elseif isfield(kinetic_data_table,'Mode')
    my_median = cell_string2num(kinetic_data_table.Mode(ind));
  elseif ~isfield(kinetic_data_table,'Mean')
    if ~isfield(kinetic_data_table,'Min')
      if ~isfield(kinetic_data_table,'Max')
        if length(data_file)
          warning('- (kinetic_data_load.m): No column with data values found');
        end
      end
    end
  end

  if isfield(kinetic_data_table,'Mean')
    my_mean = cell_string2num(kinetic_data_table.Mean(ind));
  end
  my_median = column(my_median) .* unit_factor;
  my_mean   = column(my_mean)   .* unit_factor;
  % each row is read from what it gives: rows with a Mean use the Mean, the other rows
  % use the Median (or Value, or Mode)
  has_mean = column(isfinite(my_mean));
  flag_mean_is_given = any(has_mean);

  % Keq, dmu0 and mu0 depend on the standard concentration; they are clipped further below,
  % after their conversion to 1 mM
  if options.enforce_ranges & ~any(strcmp(symbol, {'Keq','dmu0','mu0'}))

    ind_mean_too_low    = find(my_mean   < allowed_min);
    ind_mean_too_high   = find(my_mean   > allowed_max);
    ind_median_too_low  = find(my_median < allowed_min);
    ind_median_too_high = find(my_median > allowed_max);

    if length(ind_mean_too_low) + length(ind_mean_too_high) + length(ind_median_too_low) + length(ind_median_too_high)
      % always reported: values outside the prior bounds often point to errors in the data file
      % (e.g. wrong units, wrong standard concentration, numbers damaged by a spreadsheet program)
      file_name = '';
      if ischar(data_file), file_name = [' in file ' data_file]; end
      clipped_values = [my_mean(ind_mean_too_low); my_mean(ind_mean_too_high); my_median(ind_median_too_low); my_median(ind_median_too_high)];
      warning('kinetic_data_load:clipped', '%d %s data values%s are outside the allowed range [%g, %g] of the prior table and are replaced by the bounds (values: %s)', length(clipped_values), symbol, file_name, allowed_min, allowed_max, mat2str(column(clipped_values)', 4));
      my_mean(ind_mean_too_low)      = allowed_min;
      my_mean(ind_mean_too_high)     = allowed_max;
      my_median(ind_median_too_low)  = allowed_min;
      my_median(ind_median_too_high) = allowed_max;
    end

  end

  switch scaling
    case 'Multiplicative'
      ind_zero_values = find([my_mean==0]+[my_median==0]);
      if length(ind_zero_values)
        if verbose
          display(sprintf('- (kinetic_data_load.m): The data for quantity "%s" contain zero values. I will ignore them', symbol));
        end
        my_mean(ind_zero_values)  = nan;
        my_median(ind_zero_values)= nan;
      end
  end

  if isfield(kinetic_data_table,'Std')
    my_std = column(cell_string2num(kinetic_data_table.Std(ind))) .* unit_factor;
  end
  ind_zero_values = find(my_std==0);
  if length(ind_zero_values)
    if verbose
      display(sprintf('- (kinetic_data_load.m): The data for quantity "%s" contain zero standard deviations. I will ignore them', symbol));
    end
    my_std(ind_zero_values)=nan;
  end

  if options.flag_invent_std
    indices_std_missing = find( [isfinite(my_mean) + isfinite(my_median)] .* [~isfinite(my_std)]);
    if verbose
      if length(indices_std_missing)
        if verbose
          display(sprintf('    Quantity %s: Inventing standard deviations',symbol));
        end
      end
    end

    %if options.use_python_version_defaults,
    %% Possibility 1: complete missing data error by using default geometric standard deviation
    switch scaling
      case 'Additive'
        my_std_guess = errstd * ones(size(my_median));
      case 'Multiplicative'
        [~,my_std_guess] = lognormal_log2normal(log(my_median),log(errgeomstd) * ones(size(my_median)));
        my_std_guess(has_mean) = my_mean(has_mean) * sqrt(exp(log(errgeomstd).^2)-1); % formula assuming log-normal distribution
    end
    %else
    %  %% Possibility 2: complete missing data error by default standard deviation
    %  my_std_guess = errstd * ones(size(my_std));
    %end
    my_std(indices_std_missing) = my_std_guess(indices_std_missing);
  end

  switch scaling
    case 'Additive'
      my_median(has_mean)  = my_mean(has_mean);
      my_mean(~has_mean)   = my_median(~has_mean);
      my_geomstd = nan * my_mean;
    case 'Multiplicative'
      my_geomstd = nan * my_mean;
      %% rows without a Mean: median and predefined geometric standard deviation (THIS IS A FIX!)
      my_mean_ln = log(my_median);
      my_std_ln  = log(errgeomstd) * ones(size(my_mean_ln));
      [my_mean_from_median, my_std_from_median] = lognormal_log2normal(my_mean_ln,my_std_ln);
      my_mean(~has_mean) = my_mean_from_median(~has_mean);
      my_std(~has_mean)  = my_std_from_median(~has_mean);
      %% rows with a Mean
      if flag_mean_is_given
        [mean_ln_from_mean, std_ln_from_mean] = lognormal_normal2log(my_mean(has_mean), my_std(has_mean));
        my_mean_ln(has_mean) = mean_ln_from_mean;
        my_std_ln(has_mean)  = std_ln_from_mean;
        ii = find(has_mean);
        ii = ii(isfinite(mean_ln_from_mean));
        my_median(ii) = exp(my_mean_ln(ii));
      end
      my_geomstd(isfinite(my_std_ln)) = exp(my_std_ln(isfinite(my_std_ln)));
  end

  if isfield(kinetic_data_table,'Min')
    my_lower = column(cell_string2num(kinetic_data_table.Min(ind))) .* unit_factor;
  end

  if isfield(kinetic_data_table,'Max')
    my_upper = column(cell_string2num(kinetic_data_table.Max(ind))) .* unit_factor;
  end

  %% Determine reaction and species indices in the model

  rindices = [];
  cindices = [];

  if length(kinetic_data_table.QuantityType)

    switch related_element

      case 'Species'
        if isfield(kinetic_data_table,options.compound_column_name)
          rindices = label_names(kinetic_data_table.(options.compound_column_name)(ind),metabolites);%,'multiple');
        else
          if verbose
            display(sprintf('- (kinetic_data_load.m): Looking for %s data: Compound IDs cannot be matched',symbol));
          end
          rindices = repmat(0,length(ind),1);
          if verbose
            if isfield(kinetic_data, symbol)
              if verbose
                display(sprintf('- (kinetic_data_load.m): Looking for %s data: Compound IDs cannot be matched',symbol));
              end
            end
          end
        end
        cindices = repmat(1,length(rindices),1);
        if find(rindices==0)
          if verbose
            display(sprintf('- (kinetic_data_load.m): Unknown species ID for %s encountered in data file',symbol));
          end
          if verbose
            unknown_species_ids = mytable(kinetic_data_table.(options.compound_column_name)(ind(find(rindices==0))),0)
          else
            if verbose
              display('Set option "verbose" to see the species ID');
            end
          end
        end

      case 'Reaction'

        if isfield(kinetic_data_table,options.reaction_column_name)
          rindices = label_names(kinetic_data_table.(options.reaction_column_name)(ind),reactions);%,'multiple');
        else
          if verbose
            display(sprintf('- (kinetic_data_load.m): Looking for %s data: Reaction IDs cannot be matched',symbol));
          end
          rindices = repmat(1,length(ind),1);
          if verbose
            if isfield(kinetic_data, symbol)
              if verbose
                display(sprintf('- (kinetic_data_load.m): Looking for %s data: Reaction IDs cannot be matched',symbol));
              end
            end
          end
        end
        cindices = repmat(1,length(rindices),1);
        if find(rindices==0)
          if verbose
            display(sprintf('- (kinetic_data_load.m): Unknown reaction ID for %s encountered in data file',symbol));
          end
          if verbose
            unknown_reaction_ids = mytable(kinetic_data_table.(options.reaction_column_name)(ind(find(rindices==0))),0)
          end
        end

      case 'Reaction/Species'
        if isfield(kinetic_data_table,options.reaction_column_name) * isfield(kinetic_data_table,options.compound_column_name)
          rindices = label_names(kinetic_data_table.(options.reaction_column_name)(ind),reactions);%,  'multiple');
          cindices = label_names(kinetic_data_table.(options.compound_column_name)(ind),metabolites);%,'multiple');
        else
          if verbose
            display(sprintf('    Quantity %s: Joint Compound and Reaction IDs cannot be matched',symbol));
          end
          rindices = repmat(1,length(ind),1);
          cindices = repmat(1,length(rindices),1);
        end
        if find(rindices==0)
          if verbose
            display(sprintf('- (kinetic_data_load.m): Unknown reaction ID for %s encountered in data file',symbol));
          end
          if verbose
            unknown_reaction_ids = mytable(kinetic_data_table.(options.reaction_column_name)(ind(find(rindices==0))),0)
            species_ids = mytable(kinetic_data_table.(options.compound_column_name)(ind(find(rindices==0))),0)
          else
            if verbose
              display('Set option "verbose" to see the reaction ID');
            end
          end
        end
        if find(cindices==0)
          if verbose
            display(sprintf('- (kinetic_data_load.m): Unknown species ID for %s encountered in data file',symbol));
          end
          if verbose
            unknown_species_ids = mytable(kinetic_data_table.(options.compound_column_name)(ind(find(cindices==0))),0)
            reaction_ids = mytable(kinetic_data_table.(options.reaction_column_name)(ind(find(cindices==0))),0)
          else
            if verbose
              display('Set option "verbose" to see the species ID');
            end
          end
        end

      case 'None'

    end

  end

  if isempty(rindices), rindices =[]; end
  if isempty(cindices), cindices =[]; end


  %% ----------------------------------------------------------------------------
  %% Average over multiple numerical values for the same quantity

  %DISPLAY collected values
  %display(sprintf('%s - %s',symbol, related_element))
  %ind_f = find(isfinite(my_median));
  %[rindices(ind_f), cindices(ind_f),my_median(ind_f)]

  if max(rindices)>10^6, error('Weird error'); end
  labels = rindices + 10^7 * cindices;
  labels_unique = unique(labels);
  if length(labels_unique)
    new = struct;
    for it5 = 1:length(labels_unique)
      my_ind               = find(labels_unique(it5)==labels);
      %% ALTERNATIVE: use only the last data value: my_ind=my_ind(end);
      new.rindices(it5,1)  = rindices(my_ind(1));
      new.cindices(it5,1)  = cindices(my_ind(1));
      new.my_median(it5,1) = mean(my_median(my_ind),'omitnan');
      new.my_mean(it5,1)   = mean(my_mean(my_ind),'omitnan');
      new.my_std(it5,1)    = mean(my_std(my_ind),'omitnan');
      new.my_geomstd(it5,1)    = mean(my_geomstd(my_ind),'omitnan');
      new.my_mean_ln(it5,1)= mean(my_mean_ln(my_ind),'omitnan');
      new.my_std_ln(it5,1) = mean(my_std_ln(my_ind),'omitnan');
      new.my_upper(it5,1)  = min(my_upper(my_ind));
      new.my_lower(it5,1)  = max(my_lower(my_ind));
      %% changed 2026-11-22: repeated values of multiplicative quantities are combined by their
      %% geometric mean (mean of ln values; as stated in the SBtab specification); before, the
      %% medians were averaged arithmetically (options.repeated_values_mean = 'arithmetic')
      if length(my_ind) > 1 && strcmp(scaling, 'Multiplicative') && strcmp(options.repeated_values_mean, 'geometric')
        new.my_median(it5,1) = exp(new.my_mean_ln(it5,1));
        if isfinite(new.my_mean_ln(it5,1)) && isfinite(new.my_std_ln(it5,1))
          [new.my_mean(it5,1), new.my_std(it5,1)] = lognormal_log2normal(new.my_mean_ln(it5,1), new.my_std_ln(it5,1));
        end
      end
    end
    ind_ok = find([new.rindices .* new.cindices] ~=0);
    rindices  = new.rindices(ind_ok);
    cindices  = new.cindices(ind_ok);
    my_median = new.my_median(ind_ok);
    my_mean   = new.my_mean(ind_ok);
    my_std    = new.my_std(ind_ok);
    my_geomstd    = new.my_geomstd(ind_ok);
    my_mean_ln= new.my_mean_ln(ind_ok);
    my_std_ln = new.my_std_ln(ind_ok);
    my_upper  = new.my_upper(ind_ok);
    my_lower  = new.my_lower(ind_ok);
  end

  %% -----------------------------------------------------------

  quantity_entry          = struct;
  quantity_entry.scaling  = scaling;
  quantity_entry.median = nan * zeros(ss);
  quantity_entry.mean   = nan * zeros(ss);
  quantity_entry.std    = nan * zeros(ss);
  quantity_entry.lower  = nan * zeros(ss);
  quantity_entry.upper  = nan * zeros(ss);
  switch scaling
    case 'Multiplicative'
      quantity_entry.mean_ln = nan * zeros(ss);
      quantity_entry.std_ln  = nan * zeros(ss);
  end

  %% Copy values to data structure quantity_entry
  %% this doesn't work for duplicate values: only the last value is accepted
  %% also doesn't work for values that have to appear in several places in the model

  ind_ok = find((rindices~=0).*(cindices~=0));

  for itt = 1:length(ind_ok)
    quantity_entry.median(rindices(ind_ok(itt)),cindices(ind_ok(itt)))  = my_median(ind_ok(itt));
    quantity_entry.mean(rindices(ind_ok(itt)),cindices(ind_ok(itt)))    = my_mean(ind_ok(itt));
    quantity_entry.std(rindices(ind_ok(itt)), cindices(ind_ok(itt)))    = my_std(ind_ok(itt));
    quantity_entry.lower(rindices(ind_ok(itt)),cindices(ind_ok(itt)))   = my_lower(ind_ok(itt));
    quantity_entry.upper(rindices(ind_ok(itt)), cindices(ind_ok(itt)))  = my_upper(ind_ok(itt));
    switch scaling
      case 'Multiplicative'
        quantity_entry.mean_ln(rindices(ind_ok(itt)), cindices(ind_ok(itt))) = my_mean_ln(ind_ok(itt));
        quantity_entry.std_ln(rindices(ind_ok(itt)), cindices(ind_ok(itt)))  = my_std_ln(ind_ok(itt));
        quantity_entry.geomstd(rindices(ind_ok(itt)), cindices(ind_ok(itt))) = my_geomstd(ind_ok(itt));
    end
  end

  switch scaling
    case 'Multiplicative'
      if flag_mean_is_given
        % entries without a usable mean and std keep the values computed from their median
        ii = find(isfinite(quantity_entry.mean) & isfinite(quantity_entry.std));
        [quantity_entry.mean_ln(ii), quantity_entry.std_ln(ii)] = lognormal_normal2log(quantity_entry.mean(ii), quantity_entry.std(ii));
        quantity_entry.median(ii) = exp(quantity_entry.mean_ln(ii));
      else
        quantity_entry.mean_ln = log(quantity_entry.median);
        ii = find(isfinite(quantity_entry.std_ln));
        [quantity_entry.mean(ii), quantity_entry.std(ii)] = lognormal_log2normal(quantity_entry.mean_ln(ii), quantity_entry.std_ln(ii));
      end
      quantity_entry.geomstd = exp(quantity_entry.std_ln);
      quantity_entry.lower_ln = log(quantity_entry.lower);
      quantity_entry.upper_ln = log(quantity_entry.upper);
    case 'Additive'
      quantity_entry.geomstd = nan * quantity_entry.mean;
  end

  kinetic_data.(symbol) = quantity_entry;

end

if flag_construct_empty_data_structure
  return
end


% --------------------------------------------------------------------------------------
% make sure important fields in kinetic_data are considered

% convert Keq, dmu0 and mu0 values from the standard concentration of the data file to 1 mM
% (the standard concentration used in kinetic_data); a data file that contains such values must
% declare its standard concentration (table attribute StandardConcentration)

standard_concentration = '';

if length(kinetic_data_sbtab)
  table_attributes = sbtab_table_get_attributes(kinetic_data_sbtab);
  if isfield(table_attributes,'StandardConcentration')
    standard_concentration = table_attributes.StandardConcentration;
  end
end

has_thermodynamic_data = 0;
for my_symbol = {'Keq','dmu0','mu0'}
  if isfield(kinetic_data, my_symbol{1})
    has_thermodynamic_data = has_thermodynamic_data | any(isfinite(kinetic_data.(my_symbol{1}).median(:))) | any(isfinite(kinetic_data.(my_symbol{1}).mean(:)));
  end
end

if isempty(standard_concentration)
  if has_thermodynamic_data
    file_name = '';
    if ischar(data_file), file_name = [' ' data_file]; end
    error(sprintf('The data table%s contains equilibrium constants, standard chemical potentials or standard Gibbs free energies of reaction, but does not declare a standard concentration.\nPlease add the table attribute StandardConcentration=''1M'' or ''1mM'' to its !!SBtab line.', file_name));
  end
  standard_concentration = '1 mM'; % no thermodynamic data: no conversion needed
end
c_data_in_mM = standard_concentration_in_mM(standard_concentration);

if c_data_in_mM ~= 1 & (isfield(kinetic_data,'Keq') | isfield(kinetic_data,'dmu0') | isfield(kinetic_data,'mu0'))
  ind_water = network_find_water_and_protons(network);   % water and protons are not counted (protons: since 2026-11-23)
  N_for_dissolved_compounds = network.N;
  N_for_dissolved_compounds(ind_water,:) = 0;
  molecularity_mismatch = full(sum(N_for_dissolved_compounds,1));
  % Keq (standard concentration 1 mM) = Keq (data file) * (c_data / 1 mM) ^ molecularity_mismatch
  keq_factor = c_data_in_mM.^column(molecularity_mismatch);
  if isfield(kinetic_data,'Keq')
    kinetic_data.Keq.median   = kinetic_data.Keq.median   .* keq_factor;
    kinetic_data.Keq.mean     = kinetic_data.Keq.mean     .* keq_factor;
    kinetic_data.Keq.std      = kinetic_data.Keq.std      .* keq_factor;
    kinetic_data.Keq.lower    = kinetic_data.Keq.lower    .* keq_factor;
    kinetic_data.Keq.upper    = kinetic_data.Keq.upper    .* keq_factor;
    kinetic_data.Keq.mean_ln  = kinetic_data.Keq.mean_ln   + log(keq_factor);
    kinetic_data.Keq.lower_ln = kinetic_data.Keq.lower_ln  + log(keq_factor);
    kinetic_data.Keq.upper_ln = kinetic_data.Keq.upper_ln  + log(keq_factor);
  end
  if isfield(kinetic_data,'dmu0')
    kinetic_data.dmu0.median   = kinetic_data.dmu0.median   - RT * log(keq_factor);
    kinetic_data.dmu0.mean     = kinetic_data.dmu0.mean     - RT * log(keq_factor);
    kinetic_data.dmu0.lower    = kinetic_data.dmu0.lower    - RT * log(keq_factor);
    kinetic_data.dmu0.upper    = kinetic_data.dmu0.upper    - RT * log(keq_factor);
  end
  if isfield(kinetic_data,'mu0')
    % mu0 (1 mM) = mu0 (data file) - RT * ln(c_data / 1 mM); water and protons are not converted
    mu0_shift = - RT * log(c_data_in_mM) * ones(length(network.metabolites),1);
    mu0_shift(ind_water) = 0;
    kinetic_data.mu0.median   = kinetic_data.mu0.median   + mu0_shift;
    kinetic_data.mu0.mean     = kinetic_data.mu0.mean     + mu0_shift;
    kinetic_data.mu0.lower    = kinetic_data.mu0.lower    + mu0_shift;
    kinetic_data.mu0.upper    = kinetic_data.mu0.upper    + mu0_shift;
  end
  if verbose
    display(sprintf('- (kinetic_data_load.m): converting equilibrium constants, standard chemical potentials and standard reaction GFE from standard concentration %s to 1 mM.', standard_concentration));
  end
end

% clip Keq, dmu0 and mu0 to the prior bounds; the bounds refer to the standard concentration of
% the prior table and are converted to 1 mM (the data were converted above)
if options.enforce_ranges
  for my_symbol = {'Keq','dmu0','mu0'}
    my_symbol = my_symbol{1};
    if ~isfield(kinetic_data, my_symbol), continue; end
    ind_prior   = find(strcmp(parameter_prior.Symbol, my_symbol));
    if isempty(ind_prior), continue; end
    allowed_min = eval(parameter_prior.LowerBound{ind_prior});
    allowed_max = eval(parameter_prior.UpperBound{ind_prior});
    % shift of ln Keq, dmu0 or mu0 from the prior's standard concentration to 1 mM
    shift = column(prior_standard_concentration_shift(parameter_prior, my_symbol, network));
    entry = kinetic_data.(my_symbol);
    switch my_symbol
      case 'Keq', lb = allowed_min * exp(shift); ub = allowed_max * exp(shift);
      otherwise,  lb = allowed_min + shift;      ub = allowed_max + shift;
    end
    lb = lb .* ones(size(entry.median));
    ub = ub .* ones(size(entry.median));
    n_clipped = 0;
    for fn = {'median','mean'}
      v = entry.(fn{1});
      too_low  = v < lb;
      too_high = v > ub;
      n_clipped = n_clipped + sum(too_low(:)) + sum(too_high(:));
      v(too_low)  = lb(too_low);
      v(too_high) = ub(too_high);
      entry.(fn{1}) = v;
    end
    if strcmp(my_symbol,'Keq')
      v = entry.mean_ln;
      v = max(min(v, log(ub)), log(lb));
      entry.mean_ln(isfinite(v)) = v(isfinite(v));
    end
    if n_clipped
      % always reported (see above)
      prior_sc = '1 mM';
      if isfield(parameter_prior,'standard_concentration'), prior_sc = parameter_prior.standard_concentration; end
      warning('kinetic_data_load:clipped', '%d %s data values are outside the allowed range and are replaced by the bounds (prior bounds %g and %g for standard concentration %s, converted to 1 mM)', n_clipped, my_symbol, allowed_min, allowed_max, prior_sc);
    end
    kinetic_data.(my_symbol) = entry;
  end
end



% --------------------------------------------------------------------------------------
% lower and upper values: make sure important fields in kinetic_data are considered

if isfield(kinetic_data,'Keq')
  if sum(isfinite(kinetic_data.Keq.lower_ln )) == 0
    kinetic_data.Keq.lower_ln = log(kinetic_data.Keq.lower);
  end

  if sum(isfinite(kinetic_data.Keq.upper_ln )) == 0
    kinetic_data.Keq.upper_ln = log(kinetic_data.Keq.upper);
  end
end

if isfield(kinetic_data,'Kcatf')
  if sum(isfinite(kinetic_data.Kcatf.lower_ln )) == 0
    kinetic_data.Kcatf.lower_ln = log(kinetic_data.Kcatf.lower);
  end

  if sum(isfinite(kinetic_data.Kcatf.upper_ln )) == 0
    kinetic_data.Kcatf.upper_ln = log(kinetic_data.Kcatf.upper);
  end

  if sum(isfinite(kinetic_data.Kcatr.lower_ln )) == 0
    kinetic_data.Kcatr.lower_ln = log(kinetic_data.Kcatr.lower);
  end

  if sum(isfinite( kinetic_data.Kcatr.upper_ln )) == 0
    kinetic_data.Kcatr.upper_ln = log(kinetic_data.Kcatr.upper);
  end
end


% ----------------------------------------------------------------
% if Keq values are missing, get them from dmu0 values

if isfield(kinetic_data,'Keq') * isfield(kinetic_data,'dmu0')
  if verbose
    display('- (kinetic_data_load.m): Completing missing Keq values based on standard Gibbs free energies of reaction (in kinetic_data_load)');
  end
  ind_missing = find(isnan(kinetic_data.Keq.median));
  kinetic_data.Keq.median(ind_missing) = exp(-1/RT * kinetic_data.dmu0.median(ind_missing));
  kinetic_data.Keq.mean_ln(ind_missing)  = -1/RT * kinetic_data.dmu0.mean(ind_missing);
  kinetic_data.Keq.std_ln(ind_missing)   =  1/RT * kinetic_data.dmu0.std(ind_missing);
  [kinetic_data.Keq.mean(ind_missing),kinetic_data.Keq.std(ind_missing)] = lognormal_log2normal(kinetic_data.Keq.mean_ln(ind_missing),kinetic_data.Keq.std_ln(ind_missing));
  kinetic_data.Keq.geomstd(ind_missing)   =  exp(kinetic_data.Keq.std_ln(ind_missing));
end
