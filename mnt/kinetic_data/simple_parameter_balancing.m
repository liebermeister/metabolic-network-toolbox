function [kinetics, info, parameter_table] = simple_parameter_balancing(network, data, options)

% SIMPLE_PARAMETER_BALANCING Complete kinetic constants by a simple rule ("poor man's parameter balancing")
%
% [kinetics, info, parameter_table] = simple_parameter_balancing(network, data, options)
%
% A simple, transparent alternative to parameter balancing, for kinetic constants only. The
% equilibrium constants are assumed to be given; the other kinetic constants of the modular rate
% law (common saturable rate law) are obtained as follows:
%
%   1. Repeated data values for the same quantity (e.g. several KM values for one reaction and
%      compound) are combined by their geometric mean (done by kinetic_data_load).
%   2. Missing values of substrate catalytic rate constants (kcat+), Michaelis constants (KM),
%      and activation and inhibition constants (KA, KI; only for regulation arrows in the model)
%      are set to the median of their prior distribution (prior table).
%   3. For each reaction, the product catalytic rate constant (kcat-) is computed from the
%      Haldane relationship  Keq = kcat+ / kcat- * prod_i KM_i^n_i  (n_i: stoichiometric
%      coefficient, positive for products). Data for kcat- are ignored.
%
% Unlike parameter balancing, the method does not use uncertainties, does not adjust any data
% value, and does not enforce bounds (values outside the prior bounds are only reported).
% The method should preferably be applied to models whose reactions are oriented along a given
% flux distribution (so that kcat+ refers to the actual flux direction), but this is not required.
%
% Inputs
%   network   network structure (Metabolic Network Toolbox)
%   data      kinetic and thermodynamic data: SBtab file name, SBtab table or document object, or a
%             cell array of these (read with kinetic_data_load; mapped to the model by the IDs in
%             !Reaction and !Compound unless options.kinetic_data_options says otherwise);
%             alternatively, a kinetic_data structure (output of kinetic_data_load)
%   options   struct with optional fields (defaults in brackets):
%     .prior_file              prior table (file name or SBtab object) [mnt_prior_file]
%     .missing_keq             what to do if a reaction has no equilibrium constant (and no standard
%                              Gibbs free energy of reaction): 'error' or 'prior' (prior median,
%                              with a warning) ['error']
%     .rate_law_ignore_metabolites  metabolite IDs (cell array) that do not appear in the rate laws:
%                              no KM values, not used in the Haldane relationship (e.g. water). The
%                              equilibrium constants must be defined in the same way. [{}]
%     .kinetic_data_options    options passed to kinetic_data_load [struct]; default here: enforce_ranges = 0
%                              (data are not clipped to the prior bounds, since equilibrium constants are
%                              taken as given; values outside the bounds are reported in info.outside_prior_bounds)
%     .standard_concentration  standard concentration of Keq in parameter_table ('1 mM' or '1 M') ['1 mM']
%
% Outputs
%   kinetics         kinetics structure (type 'cs'): fields Keq, Kcatf, Kcatr, KV, KM, KA, KI, h, u, c
%                    (all constants refer to the standard concentration 1 mM; units mM, 1/s)
%   info             struct with
%     .source        struct with fields Keq, Kcatf, Kcatr, KM, KA, KI: cell arrays (same shape as the
%                    kinetic constants) with entries 'data', 'prior median', 'Haldane' (or '' where the
%                    constant is not defined)
%     .counts        table-like struct: number of values from data and from the prior, per quantity
%     .outside_prior_bounds  list of constants outside the bounds of the prior table (text)
%     .prior_file    prior table used (file name, if given as a file)
%     .kinetic_data  kinetic data structure (after kinetic_data_load)
%   parameter_table  SBtab table (TableID 'Parameter', value column !Value, written by
%                    modular_rate_law_to_sbtab) with attribute Method='simple-parameter-balancing'
%
% See also: kinetic_data_load, parameter_balancing_prior, modular_rate_law_to_sbtab;
% Python version: modeling-toolkit simple-parameter-balancing

eval(default('options', 'struct'));

options_default = struct('prior_file', [], 'missing_keq', 'error', 'rate_law_ignore_metabolites', {{}}, ...
                         'kinetic_data_options', struct, 'standard_concentration', '1 mM');
options = join_struct(options_default, options);
if isempty(options.prior_file), options.prior_file = mnt_prior_file; end

[nm, nr] = size(network.N);

% ------------------------------------------------------------
% Prior table and data

parameter_prior = parameter_balancing_prior([], options.prior_file);

quantities = {'equilibrium constant', 'standard Gibbs free energy of reaction', ...
              'substrate catalytic rate constant', 'product catalytic rate constant', ...
              'Michaelis constant', 'activation constant', 'inhibitory constant'};

if isstruct(data) && isfield(data, 'KM') && isfield(data.KM, 'median')
  kinetic_data = data;
else
  kinetic_data_options = join_struct(struct('enforce_ranges', 0), options.kinetic_data_options);
  kinetic_data = kinetic_data_load(quantities, parameter_prior, network, data, kinetic_data_options);
end

prior_median = @(quantity) prior_value(parameter_prior, quantity);

% ------------------------------------------------------------
% Which constants exist in the rate laws

ind_ignore = find(ismember(network.metabolites, options.rate_law_ignore_metabolites));
N_rate_law = network.N;
N_rate_law(ind_ignore, :) = 0;
is_reactant = (N_rate_law' ~= 0);                       % nr x nm, defines the KM values

if isfield(network, 'regulation_matrix') && ~isempty(network.regulation_matrix)
  is_activator = network.regulation_matrix > 0;
  is_inhibitor = network.regulation_matrix < 0;
else
  is_activator = false(nr, nm);
  is_inhibitor = false(nr, nm);
end

% ------------------------------------------------------------
% Equilibrium constants (given)

Keq = data_median(kinetic_data, 'Keq', [nr, 1]);
source.Keq = repmat({'data'}, nr, 1);
dmu0 = data_median(kinetic_data, 'dmu0', [nr, 1]);
ind = find(~isfinite(Keq) & isfinite(dmu0));
Keq(ind) = exp(-dmu0(ind) / RT);
ind_missing = find(~isfinite(Keq));
if ~isempty(ind_missing)
  switch options.missing_keq
    case 'prior'
      warning('simple_parameter_balancing: %d reactions without equilibrium constant; using the prior median', length(ind_missing));
      Keq(ind_missing) = prior_median('equilibrium constant');
      source.Keq(ind_missing) = {'prior median'};
    otherwise
      error('simple_parameter_balancing: no equilibrium constant for reactions %s', strjoin(network.actions(ind_missing), ', '));
  end
end

% ------------------------------------------------------------
% kcat+, KM, KA, KI: data values, else prior median

[Kcatf, source.Kcatf] = fill_from_prior(data_median(kinetic_data, 'Kcatf', [nr, 1]), true(nr, 1), prior_median('substrate catalytic rate constant'));
[KM,    source.KM   ] = fill_from_prior(data_median(kinetic_data, 'KM', [nr, nm]),   is_reactant,  prior_median('Michaelis constant'));
[KA,    source.KA   ] = fill_from_prior(data_median(kinetic_data, 'KA', [nr, nm]),   is_activator, prior_median('activation constant'));
[KI,    source.KI   ] = fill_from_prior(data_median(kinetic_data, 'KI', [nr, nm]),   is_inhibitor, prior_median('inhibitory constant'));

% ------------------------------------------------------------
% kcat- from the Haldane relationship (data for kcat- are ignored)

log_KM = zeros(nr, nm);
log_KM(is_reactant) = log(KM(is_reactant));
log_prod_KM = sum(N_rate_law' .* log_KM, 2);          % ln( prod_products KM / prod_substrates KM )
Kcatr = exp(log(Kcatf) - log(Keq) + log_prod_KM);
source.Kcatr = repmat({'Haldane'}, nr, 1);

n_kcatr_data = sum(isfinite(data_median(kinetic_data, 'Kcatr', [nr, 1])));

% ------------------------------------------------------------
% Kinetics structure

kinetics       = set_kinetics(network, 'cs');
kinetics.Keq   = Keq;
kinetics.Kcatf = Kcatf;
kinetics.Kcatr = Kcatr;
kinetics.KV    = sqrt(Kcatf .* Kcatr);
kinetics.KM    = sparse(KM .* is_reactant);
kinetics.KA    = sparse(KA .* is_activator);
kinetics.KI    = sparse(KI .* is_inhibitor);
kinetics.h     = ones(nr, 1);

% ------------------------------------------------------------
% Report

info = struct;
info.source       = source;
info.prior_file   = options.prior_file;
info.kinetic_data = kinetic_data;
q = {'Keq', 'Kcatf', 'Kcatr', 'KM', 'KA', 'KI'};
for it = 1:length(q)
  s = source.(q{it});
  info.counts.(q{it}) = struct('data', sum(strcmp(s(:), 'data')), 'prior_median', sum(strcmp(s(:), 'prior median')), ...
                               'haldane', sum(strcmp(s(:), 'Haldane')));
end
info.counts.Kcatr_data_ignored = n_kcatr_data;

info.outside_prior_bounds = {};
check = {'Kcatf', 'substrate catalytic rate constant', Kcatf, true(nr, 1); ...
         'Kcatr', 'product catalytic rate constant',   Kcatr, true(nr, 1); ...
         'KM',    'Michaelis constant',                KM,    is_reactant};
for it = 1:size(check, 1)
  [lb, ub] = prior_bounds(parameter_prior, check{it, 2});
  [ir, im] = find(check{it, 4} & (check{it, 3} < lb | check{it, 3} > ub));
  for k = 1:length(ir)
    label = network.actions{ir(k)};
    if strcmp(check{it, 1}, 'KM'), label = [label ', ' network.metabolites{im(k)}]; end
    info.outside_prior_bounds{end+1, 1} = sprintf('%s (%s) = %g outside prior bounds [%g, %g]', ...
                                                  check{it, 1}, label, check{it, 3}(ir(k), im(k)), lb, ub);
  end
end

% ------------------------------------------------------------
% SBtab table

if nargout > 2
  network.kinetics = kinetics;
  opt = struct('use_sbml_ids', 0, 'adjust_ids', 0, 'write_concentrations', 0, 'write_enzyme_concentrations', 0, ...
               'write_standard_chemical_potential', 0, 'flag_minimal_output', 1, ...
               'standard_concentration', options.standard_concentration);
  parameter_table = modular_rate_law_to_sbtab(network, [], opt);
  parameter_table.attributes.TableName = 'Kinetic constants (simple parameter balancing)';
  % column !Source: 'data', 'prior median' or 'Haldane' (as in the Python version)
  qt  = sbtab_table_get_column(parameter_table, 'QuantityType');
  rea = sbtab_table_get_column(parameter_table, 'Reaction');
  cmp = sbtab_table_get_column(parameter_table, 'Compound');
  symbols = struct('equilibrium_constant', 'Keq', 'substrate_catalytic_rate_constant', 'Kcatf', ...
                   'product_catalytic_rate_constant', 'Kcatr', 'Michaelis_constant', 'KM', ...
                   'activation_constant', 'KA', 'inhibitory_constant', 'KI');
  row_source = repmat({'Haldane'}, length(qt), 1);   % catalytic rate constant geometric mean
  for k = 1:length(qt)
    field = strrep(qt{k}, ' ', '_');
    if ~isfield(symbols, field), continue; end
    s = source.(symbols.(field));
    ir = find(strcmp(network.actions, rea{k}));
    if size(s, 2) == 1
      row_source{k} = s{ir};
    else
      row_source{k} = s{ir, find(strcmp(network.metabolites, cmp{k}))};
    end
  end
  parameter_table = sbtab_table_add_column(parameter_table, 'Source', row_source);
  parameter_table.attributes.Method    = 'simple-parameter-balancing';
  if ischar(options.prior_file)
    [~, prior_name, prior_ext] = fileparts(options.prior_file);
    parameter_table.attributes.PriorTable = [prior_name prior_ext];
  end
end


% ============================================================

function x = data_median(kinetic_data, symbol, shape)
% median data values (NaN if missing); full matrix of the given shape
x = nan(shape);
if isfield(kinetic_data, symbol) && isfield(kinetic_data.(symbol), 'median')
  m = full(kinetic_data.(symbol).median);
  if isequal(size(m), shape), x = m; end
end
x(x == 0) = nan; % sparse matrices in kinetic_data store missing values as 0


function [x, source] = fill_from_prior(x, defined, prior_median)
source = repmat({''}, size(x));
source(defined & isfinite(x)) = {'data'};
ind = defined & ~isfinite(x);
x(ind) = prior_median;
source(ind) = {'prior median'};
x(~defined) = 0;


function value = prior_value(parameter_prior, quantity)
ind = find(strcmp(parameter_prior.QuantityType, quantity));
if isempty(ind), error('Quantity "%s" not found in the prior table', quantity); end
value = cell_string2num(parameter_prior.PriorMedian(ind));
if isnan(value), value = cell_string2num(parameter_prior.PriorGeometricMean(ind)); end
if strcmp(quantity, 'equilibrium constant') && isfield(parameter_prior, 'standard_concentration')
  % the prior median Keq refers to the prior's standard concentration; for Keq = 1 (default) this does not matter
end


function [lb, ub] = prior_bounds(parameter_prior, quantity)
ind = find(strcmp(parameter_prior.QuantityType, quantity));
lb = cell_string2num(parameter_prior.LowerBound(ind));
ub = cell_string2num(parameter_prior.UpperBound(ind));
