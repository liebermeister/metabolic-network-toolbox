function [checks, report] = mnt_check_model_consistency(network, state, options)

% [checks, report] = mnt_check_model_consistency(network, state, options)
%
% Consistency checks of a model with kinetic data and/or a metabolic state: the same series of checks as the
% Python command 'sbtab-toolkit check-model-consistency' (modeling-tools-toolkit). Each check is run if the data
% suffice; warnings are printed for issues, and a Markdown report is returned (and written to
% options.report_file if given).
%
% Inputs
%   network   network struct (fields N, external, reversible, actions, metabolites; optional: kinetics),
%             or the name of a model-and-state file (.mat, SBtab, SBML; read by mnt_load_model_and_state)
%   state     struct with optional fields (units mM, 1/s, mM/s, kJ/mol; standard concentration 1 mM; NaN = unknown):
%               v         fluxes
%               c         metabolite concentrations
%               u         enzyme concentrations
%               dmu       reaction Gibbs free energies
%               keq       equilibrium constants        (default: kinetics.Keq)
%               dmu0      standard reaction Gibbs free energies
%               mu0       standard chemical potentials
%               kinetics  kinetics struct with modular rate laws (default: network.kinetics)
%               c_min, c_max, u_min, u_max, v_min, v_max   bounds from the data (e.g. a ConcentrationConstraint
%                         table)
%   options   struct with optional fields
%               rtol         relative tolerance (default 0.01; log scale for multiplicative quantities)
%               atol         absolute tolerance (default 10^-9)
%               v_tol        fluxes with |v| <= v_tol count as zero (default 0)
%               prior_file   prior table (TableType QuantityInfo with LowerBound, UpperBound, e.g. mnt_prior.tsv)
%               report_file  Markdown report file
%               verbose      print a summary (default 1)
%
% Checks
%   stationarity        N_int v = 0                                    (mnt_check_stationarity)
%   ranges              values positive / non-negative, within data and prior bounds (mnt_check_value_ranges)
%   wegscheider         Wegscheider conditions for log keq (or dmu0)   (mnt_check_wegscheider)
%   thermodynamic data  keq, dmu0, mu0, dmu and c agree                (mnt_check_thermodynamic_data)
%   haldane             Haldane relationships and KV                    (mnt_check_haldane)
%   maximal velocities  Vmax = kcat u (kinetics fields Vmaxf/Vmaxr, if given)
%   driving forces      sign(v) = -sign(dmu); dmu given or computed from keq and c (mnt_check_driving_forces)
%   reversibility       irreversible reactions (network.reversible = 0) without negative fluxes; flux bounds
%   enzymes             active reactions with non-zero enzyme concentrations
%   rate laws           v agrees with the rate laws of the kinetics   (mnt_check_rate_laws)
%
% Outputs
%   checks   struct array with fields name, title, status ('passed', 'issues', 'not checked'), reason, n_tests,
%            issues (cell array of strings)
%   report   Markdown report (string)
%
% Example
%   [network, v, c, keq] = mnt_load_model_and_state('model.tsv');
%   checks = mnt_check_model_consistency(network, struct('v', v, 'c', c, 'keq', keq), ...
%                                        struct('report_file', 'model_consistency-report.md'));

eval(default('state','struct','options','struct'));

if ischar(network)
  model_file = network;
  [network, v, c, keq] = mnt_load_model_and_state(model_file);
  state = join_struct(struct('v', v, 'c', c, 'keq', keq), state);
else
  model_file = '';
end

options = join_struct(struct('rtol', 0.01, 'atol', 10^-9, 'v_tol', 0, 'prior_file', '', 'report_file', '', ...
                             'verbose', 1), options);
rtol = options.rtol; atol = options.atol; ltol = log(1 + rtol);
N    = full(network.N);
[nm, nr] = size(N);
names_r = network.actions;
names_m = network.metabolites;

f = @(name) isfield(state, name) && isnumeric(state.(name)) && any(isfinite(state.(name)(:)));
if ~(isfield(state, 'kinetics') && ~isempty(state.kinetics)) && isfield(network, 'kinetics')
  state.kinetics = network.kinetics;
end
kinetics = [];
if isfield(state, 'kinetics'), kinetics = state.kinetics; end
if ~f('keq') && ~isempty(kinetics) && isfield(kinetics, 'Keq'), state.keq = kinetics.Keq; end
if ~f('u')   && ~isempty(kinetics) && isfield(kinetics, 'u'),   state.u   = kinetics.u;   end

checks = struct('name', {}, 'title', {}, 'status', {}, 'reason', {}, 'n_tests', {}, 'issues', {});

% stationarity
C = new_check('stationarity', 'Stationary fluxes');
if f('v')
  ind_int = find(network.external == 0);
  [~, mismatch, ind_viol] = mnt_check_stationarity(N, ind_int, state.v(:,1), rtol, atol);
  C.n_tests = sum(any(N(ind_int,:), 2));
  C.issues = arrayfun(@(i) sprintf('%s: balance %g mM/s', names_m{ind_int(i)}, mismatch(i)), ...
                      find(ind_viol(:,1)), 'UniformOutput', false);
else
  C.reason = 'no fluxes';
end
checks(end+1) = finish(C);

% ranges
C = new_check('ranges', 'Values in allowed ranges');
prior = read_prior_bounds(options.prior_file);
quantities = {'c', 'concentration', 'nonnegative', names_m; 'u', 'concentration of enzyme', 'nonnegative', names_r; ...
              'keq', 'equilibrium constant', 'positive', names_r; 'v', 'rate of reaction', '', names_r; ...
              'dmu0', 'standard Gibbs free energy of reaction', '', names_r; ...
              'mu0', 'standard chemical potential', '', names_m};
kinetic_fields = {'Kcatf', 'substrate catalytic rate constant'; 'Kcatr', 'product catalytic rate constant'; ...
                  'KV', 'catalytic rate constant geometric mean'};
for it = 1:size(kinetic_fields, 1)
  if ~isempty(kinetics) && isfield(kinetics, kinetic_fields{it,1}) && ~f(lower(kinetic_fields{it,1}))
    state.(lower(kinetic_fields{it,1})) = kinetics.(kinetic_fields{it,1});
    quantities(end+1,:) = {lower(kinetic_fields{it,1}), kinetic_fields{it,2}, 'positive', names_r};
  end
end
for it = 1:size(quantities, 1)
  field = quantities{it,1};
  if ~f(field), continue; end
  x = state.(field)(:,1);
  lo = []; up = [];
  if isfield(state, [field '_min']), lo = state.([field '_min']); end
  if isfield(state, [field '_max']), up = state.([field '_max']); end
  [~, ind_data] = mnt_check_value_ranges(x, lo, up, quantities{it,3});
  ind_prior = false(size(x));
  if isfield(prior, matlab.lang.makeValidName(quantities{it,2}))
    b = prior.(matlab.lang.makeValidName(quantities{it,2}));
    [~, ind_prior] = mnt_check_value_ranges(x, b(1), b(2));
  end
  C.n_tests = C.n_tests + sum(isfinite(x));
  for i = find(ind_data | ind_prior)'
    C.issues{end+1} = sprintf('%s of %s: %g (%s)', quantities{it,2}, quantities{it,4}{i}, x(i), ...
                              ifelse(ind_data(i), 'sign or data bounds', 'prior bounds'));
  end
end
if ~C.n_tests, C.reason = 'no data values'; end
checks(end+1) = finish(C);

% Wegscheider conditions
C = new_check('wegscheider', 'Wegscheider conditions');
log_keq = nan(nr, 1);
if f('keq'),  log_keq = log(state.keq(:)); end
if f('dmu0'), ind = ~isfinite(log_keq); log_keq(ind) = -state.dmu0(ind) / RT; end
if sum(isfinite(log_keq)) >= 2
  [~, violation, K, ind_used] = mnt_check_wegscheider(N, log_keq, ltol);
  C.n_tests = size(K, 2);
  if ~C.n_tests, C.reason = 'the reactions with equilibrium constants form no cycles'; end
  for i = find(abs(violation) > ltol)'
    k = K(:,i); j = find(abs(k) > 10^-8);
    C.issues{end+1} = sprintf('cycle %s: sum k ln Keq = %g', ...
                              strjoin(arrayfun(@(l) sprintf('%.3g %s', k(l), names_r{ind_used(l)}), j', ...
                                               'UniformOutput', false), ' + '), violation(i));
  end
else
  C.reason = 'fewer than two reactions with equilibrium constants';
end
checks(end+1) = finish(C);

% thermodynamic data (keq vs dmu0 vs mu0)
C = new_check('thermodynamic data', 'Equilibrium constants, dmu0 and mu0');
data = struct;
for name = {'keq', 'dmu0', 'mu0'}
  if f(name{1}), data.(name{1}) = state.(name{1})(:,1); end
end
if length(fieldnames(data)) >= 2
  [~, mismatch] = mnt_check_thermodynamic_data(N, data);
  for name = fieldnames(mismatch)'
    m = mismatch.(name{1});
    tol = atol + rtol * RT * 10;
    C.n_tests = C.n_tests + sum(isfinite(m));
    for i = find(abs(m) > tol)'
      C.issues{end+1} = sprintf('%s: %s mismatch %g kJ/mol', names_r{i}, strrep(name{1}, '_', ' vs '), m(i));
    end
  end
else
  C.reason = 'fewer than two of keq, dmu0, mu0';
end
checks(end+1) = finish(C);

% Haldane relationships
C = new_check('haldane', 'Haldane relationships');
if ~isempty(kinetics) && all(isfield(kinetics, {'Kcatf', 'Kcatr', 'KM'})) && f('keq')
  kin = kinetics; kin.Keq = state.keq(:,1);
  [~, ind_keq, keq_haldane, ind_kv, kv_computed] = mnt_check_haldane(N, kin, ltol);
  C.n_tests = sum(isfinite(keq_haldane) & isfinite(kin.Keq(:)));
  if isfield(kin, 'KV'), C.n_tests = C.n_tests + sum(isfinite(kin.KV)); end
  for i = ind_keq'
    C.issues{end+1} = sprintf('%s: Keq = %g, kcat+/kcat- prod KM^n = %g', names_r{i}, kin.Keq(i), keq_haldane(i));
  end
  for i = ind_kv'
    C.issues{end+1} = sprintf('%s: KV = %g, sqrt(kcat+ kcat-) = %g', names_r{i}, kin.KV(i), kv_computed(i));
  end
else
  C.reason = 'no kinetics with Kcatf, Kcatr, KM and equilibrium constants';
end
checks(end+1) = finish(C);

% maximal velocities
C = new_check('maximal velocities', 'Maximal velocities');
if ~isempty(kinetics) && f('u') && any(isfield(kinetics, {'Vmaxf', 'Vmaxr'}))
  pairs = {'Vmaxf', 'Kcatf'; 'Vmaxr', 'Kcatr'};
  for it = 1:2
    if all(isfield(kinetics, pairs(it,:)))
      vmax = kinetics.(pairs{it,1})(:); kcat_u = kinetics.(pairs{it,2})(:) .* state.u(:,1);
      ok = isfinite(vmax) & isfinite(kcat_u);
      C.n_tests = C.n_tests + sum(ok);
      for i = find(ok & abs(log(vmax) - log(kcat_u)) > ltol)'
        C.issues{end+1} = sprintf('%s: %s = %g, kcat u = %g', names_r{i}, pairs{it,1}, vmax(i), kcat_u(i));
      end
    end
  end
else
  C.reason = 'no maximal velocities with enzyme concentrations';
end
checks(end+1) = finish(C);

% driving forces
C = new_check('driving forces', 'Flux directions and driving forces');
dmu_given = nan(nr,1); dmu_computed = nan(nr,1);
if f('dmu'), dmu_given = state.dmu(:,1); end
if f('c')
  dmu0 = nan(nr,1);
  if f('dmu0'), dmu0 = state.dmu0(:,1); end
  if f('keq'),  ind = ~isfinite(dmu0); dmu0(ind) = -RT * log(state.keq(ind,1)); end
  if f('mu0'),  ind = ~isfinite(dmu0); mu_r = N' * state.mu0(:,1); dmu0(ind) = mu_r(ind); end
  log_c = log(state.c(:,1)); log_c(~isfinite(log_c)) = nan;
  for i = 1:nr   % per reaction, so that unknown concentrations of other metabolites do not matter
    j = find(N(:,i));
    dmu_computed(i) = dmu0(i) + RT * N(j,i)' * log_c(j);
  end
end
both = isfinite(dmu_given) & isfinite(dmu_computed);
C.n_tests = sum(both);
for i = find(both & abs(dmu_given - dmu_computed) > atol + rtol * max(abs(dmu_given), 1))'
  C.issues{end+1} = sprintf('%s: given dmu %g kJ/mol, computed dmu %g kJ/mol', names_r{i}, dmu_given(i), ...
                            dmu_computed(i));
end
dmu = dmu_given; dmu(~isfinite(dmu)) = dmu_computed(~isfinite(dmu));
if f('v') && any(isfinite(dmu))
  [~, ind_against, ind_no_force, ind_inactive] = mnt_check_driving_forces(state.v(:,1), dmu, options.v_tol, atol);
  C.n_tests = C.n_tests + sum(isfinite(state.v(:,1)) & isfinite(dmu));
  for i = find(ind_against)'
    C.issues{end+1} = sprintf('%s: flux %g mM/s against the driving force (dmu = %g kJ/mol)', names_r{i}, state.v(i,1), dmu(i));
  end
  for i = find(ind_no_force)'
    C.issues{end+1} = sprintf('%s: active reaction (flux %g mM/s) without driving force', names_r{i}, state.v(i,1));
  end
  if any(ind_inactive) && options.verbose
    display(sprintf('  note: inactive reactions with non-zero driving forces (possible only without enzyme): %s', ...
                    strjoin(names_r(ind_inactive)', ', ')));
  end
end
if ~C.n_tests, C.reason = 'no fluxes with driving forces (dmu, or c with keq, dmu0, or mu0)'; end
checks(end+1) = finish(C);

% reversibility and flux bounds
C = new_check('reversibility', 'Irreversible reactions and flux bounds');
if f('v')
  v = state.v(:,1);
  if isfield(network, 'reversible')
    C.n_tests = sum(isfinite(v));
    for i = find(network.reversible(:) == 0 & v < -options.v_tol)'
      C.issues{end+1} = sprintf('%s: negative flux %g mM/s in an irreversible reaction', names_r{i}, v(i));
    end
  end
else
  C.reason = 'no fluxes';
end
checks(end+1) = finish(C);

% enzymes
C = new_check('enzymes', 'Enzymes of active reactions');
if f('v') && f('u')
  v = state.v(:,1); u = state.u(:,1);
  known = isfinite(v) & isfinite(u);
  C.n_tests = sum(known);
  for i = find(known & abs(v) > options.v_tol & u <= 0)'
    C.issues{end+1} = sprintf('%s: flux %g mM/s, enzyme concentration %g mM', names_r{i}, v(i), u(i));
  end
else
  C.reason = 'no fluxes with enzyme concentrations';
end
checks(end+1) = finish(C);

% rate laws
C = new_check('rate laws', 'Fluxes and rate laws');
if ~isempty(kinetics) && isfield(kinetics, 'type') && f('v') && f('c')
  kin = kinetics;
  if f('u') && isfield(kin, 'u'), kin.u = state.u(:,1); end
  try
    [~, ind_viol, v_rate_law] = mnt_check_rate_laws(network, state.c(:,1), state.v(:,1), kin, rtol, atol);
    C.n_tests = sum(isfinite(v_rate_law) & isfinite(state.v(:,1)));
    for i = find(ind_viol)'
      C.issues{end+1} = sprintf('%s: flux %g mM/s, rate law (%s) %g mM/s', names_r{i}, state.v(i,1), kin.type, ...
                                v_rate_law(i));
    end
  catch err
    C.reason = sprintf('rates could not be computed (%s)', err.message);
  end
else
  C.reason = 'no kinetics (network.kinetics or state.kinetics) with fluxes and concentrations';
end
checks(end+1) = finish(C);

% report and warnings
report = markdown_report(checks, model_file, options);
if ~isempty(options.report_file)
  fid = fopen(options.report_file, 'w'); fprintf(fid, '%s\n', report); fclose(fid);
end
for it = 1:length(checks)
  if options.verbose
    display(sprintf('  %-40s %s', checks(it).title, [checks(it).status ifelse(isempty(checks(it).reason), '', ...
                                                      [' (' checks(it).reason ')'])]));
  end
  if ~isempty(checks(it).issues)
    warning('mnt_check_model_consistency: %s: %d issues, e.g. %s', checks(it).title, length(checks(it).issues), ...
            checks(it).issues{1});
  end
end
if options.verbose && ~isempty(options.report_file)
  display(sprintf('  report: %s', options.report_file));
end


% ------------------------------------------------------------------------------------------------------------

function C = new_check(name, title)
C = struct('name', name, 'title', title, 'status', 'not checked', 'reason', '', 'n_tests', 0, 'issues', {{}});

function C = finish(C)
if ~isempty(C.issues)
  C.status = 'issues'; C.reason = '';
elseif C.n_tests > 0
  C.status = 'passed'; C.reason = '';
end

function r = ifelse(condition, a, b)
if condition, r = a; else, r = b; end

function prior = read_prior_bounds(prior_file)
% struct with a field (valid name of the quantity type) [lower, upper] for each row of a prior table
prior = struct;
if isempty(prior_file), return; end
T = sbtab_table_load(prior_file);
q  = sbtab_table_get_column(T, 'QuantityType');
lo = cell_string2num(sbtab_table_get_column(T, 'LowerBound'));
up = cell_string2num(sbtab_table_get_column(T, 'UpperBound'));
for it = 1:length(q)
  prior.(matlab.lang.makeValidName(q{it})) = [lo(it), up(it)];
end

function report = markdown_report(checks, model_file, options)
lines = {'# Model consistency report', ''};
if ~isempty(model_file), lines = [lines, {sprintf('Model: `%s`', model_file), ''}]; end
lines = [lines, {sprintf(['Tolerances: relative %g (log scale for multiplicative quantities), absolute %g ' ...
                          '(mnt_check_model_consistency).'], options.rtol, options.atol), '', ...
                 '| Check | Result | Tests | Issues |', '|---|---|---|---|'}];
for it = 1:length(checks)
  c = checks(it);
  result = strrep(c.status, 'issues', '**issues**');
  if ~isempty(c.reason), result = [result ' (' c.reason ')']; end
  lines{end+1} = sprintf('| %s | %s | %d | %d |', c.title, result, c.n_tests, length(c.issues));
end
lines{end+1} = '';
for it = 1:length(checks)
  c = checks(it);
  if isempty(c.issues), continue; end
  lines = [lines, {sprintf('## %s', c.title), ''}, cellfun(@(s) ['- ' s], c.issues(:)', 'UniformOutput', false), {''}];
end
report = strjoin(lines, newline);
