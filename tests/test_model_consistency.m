% Tests for the model consistency checks (folder model_consistency)

setup_test_path;
network = example_network;          % S1, S2 -> S3 -> S4 -> S5, S6
N = network.N;
internal = find(network.external == 0);
% shared by several sections (in script-based tests, only the code before the first section is shared)
v  = [1; 1; 2; 1; 1];                 % stationary fluxes of the example network
Nc = [-1 0 1; 1 -1 0; 0 1 -1];        % cycle A <=> B <=> C <=> A

%% mnt_check_stationarity
assert(mnt_check_stationarity(N, internal, v));
[ok, mismatch, ind] = mnt_check_stationarity(N, internal, [1; 1; 2; 1; 2]);
assert(~ok && ind(2) && abs(mismatch(2) + 1) < 1e-12);

%% mnt_check_value_ranges
[ok, ind] = mnt_check_value_ranges([1; -1; 5], 0, 4, 'nonnegative');
assert(~ok && isequal(ind, [false; true; true]));

%% mnt_check_wegscheider: cycle A <=> B <=> C <=> A (Nc)
assert(mnt_check_wegscheider(Nc, log([2; 3; 1/6])));
assert(~mnt_check_wegscheider(Nc, log([2; 3; 1])));
assert(mnt_check_wegscheider(Nc, log([2; nan; 1])));      % no cycle among known values

%% mnt_check_driving_forces
[ok, ind_against, ind_no_force] = mnt_check_driving_forces([1; 1; 0], [-1; 1; 2]);
assert(~ok && isequal(ind_against, [false; true; false]) && ~any(ind_no_force));

%% mnt_check_thermodynamic_data
[ok, m] = mnt_check_thermodynamic_data(Nc, struct('keq', [2; 3; 1/6], 'dmu0', -RT * log([2; 3; 1/6])));
assert(ok && max(abs(m.keq_dmu0)) < 1e-10);

%% mnt_check_haldane
kinetics = struct('Kcatf', [10; 10; 10], 'Kcatr', [5; 10; 10], 'KM', ones(3,3), 'Keq', [2; 1; 1]);
assert(mnt_check_haldane(Nc, kinetics));
kinetics.Keq = [2; 3; 1];
[ok, ind_keq] = mnt_check_haldane(Nc, kinetics);
assert(~ok && isequal(ind_keq, 2));

%% mnt_check_model_consistency
state = struct('v', [1; 1; 2; 1; 2], 'keq', [2; 2; 2; 2; 2], 'c', ones(6,1), 'dmu', -ones(5,1));
state.dmu(4) = 1;
if isfield(network, 'kinetics'), network = rmfield(network, 'kinetics'); end   % no rate laws
report_file = [tempname '.md'];
[checks, report] = mnt_check_model_consistency(network, state, struct('report_file', report_file, 'verbose', 0));
names = {checks.name};
status = containers.Map(names, {checks.status});
assert(strcmp(status('stationarity'), 'issues'));
assert(strcmp(status('driving forces'), 'issues'));      % given dmu differ from computed ones; R4 against force
assert(strcmp(status('rate laws'), 'not checked'));
assert(exist(report_file, 'file') == 2 && contains(report, '# Model consistency report'));
delete(report_file);

%% older functions (now based on the elementary checks)
assert(flux_check_stationarity(network, v));
