% Tests for flux analysis (flux balance analysis, flux sampling, thermodynamics)

setup_test_path;
network = example_network;
N = network.N;
internal = find(network.external == 0);

% flux signs, prior, and data for the tests of optimise_delta_mu_given_signs and optimise_mu_given_signs
v_signs = [1; 1; 2; 1; 1];
prior   = struct('mu0', struct('mean', zeros(6,1), 'cov', eye(6)));
data    = struct('log_c', struct('mean', zeros(6,1), 'std', ones(6,1)));
options = struct('epsilon_delta_mu', 0.1, 'max_delta_mu', 100);

c = fba_default_options(network);
c.zv    = [0 0 0 1 0]';
c.v_min = -ones(5,1);
c.v_max =  ones(5,1);

%% fba: stationary, within bounds, optimal
[v, value] = fba(network, c, 'linprog');
assert(max(abs(N(internal,:) * v)) < 1e-6);
assert(all(abs(v) <= 1 + 1e-6));
assert(abs(value - 1) < 1e-6);

%% pmf: stationary, reaches the required benefit
c.v_min(1) = 0; c.v_max(1) = 0.5;
v = pmf(network, c, 0.8);
assert(max(abs(N(internal,:) * v)) < 1e-6);
assert(abs(v(4) - 0.8) < 1e-6);

%% sample_feasible_v: samples are stationary and within bounds
[options, constraints] = flux_constraints_default_options(network);
constraints.v_min = -ones(5,1);
constraints.v_max =  ones(5,1);
V = sample_feasible_v(N, [1 2 5 6], constraints, options);
assert(max(max(abs(N(internal,:) * V))) < 1e-6);
assert(all(abs(V(:)) <= 1 + 1e-6));

%% sample_feasible_dmu: reaction Gibbs energies have the right signs
[options, constraints] = flux_constraints_default_options(network);
options.n_dmu_samples = 5;
v = [1 1 2 1 1]';
[dmu, success] = sample_feasible_dmu(N, [1 2 5 6], v, constraints, options);
assert(success == 1);
assert(all(all(dmu .* repmat(v, 1, size(dmu,2)) < 0)));

%% optimise_delta_mu_given_signs: reaction Gibbs energies have the signs required by the fluxes
delta_mu = optimise_delta_mu_given_signs(network.N, prior, data, v_signs, options);
assert(all(sign(delta_mu) == -sign(v_signs)));

%% optimise_mu_given_signs: reaction Gibbs energies have the signs required by the fluxes
constraints = struct('dmu_limit', 100);
delta_mu = optimise_mu_given_signs(network.N, prior, data, v_signs, options, constraints);
assert(all(sign(delta_mu) == -sign(v_signs)));

%% sample_feasible_v: lower bounds of forward fluxes are respected
N_chain = [-1 0; 1 -1; 0 1];
[~, co] = flux_constraints_default_options(N_chain);
co.v_sign = [1 1]'; co.v_min = [2 2]'; co.v_max = [10 10]';
rng(1);
v = sample_feasible_v(N_chain, [1 3]', co, struct('seed',nan,'verbose',0));
assert(all(v >= 2 - 1e-8));

%% sample_feasible_v: predefined non-zero fluxes
N_branch = [-1 0 0; 1 -1 -1; 0 1 0; 0 0 1];
[~, co] = flux_constraints_default_options(N_branch);
co.v_min = -10 * [1 1 1]'; co.v_max = 10 * [1 1 1]'; co.v_fix = [nan 3 nan]';
co.ext_signs = [-1 nan 1 1]';
rng(2);
v = sample_feasible_v(N_branch, [1 3 4]', co, struct('seed',nan,'verbose',0));
assert(abs(v(2) - 3) < 1e-8);
assert(abs(v(1) - v(2) - v(3)) < 1e-8);

%% sample_feasible_mu: rank-deficient stoichiometric matrix, all methods
N_loop = [-1 0 0 0 0; 1 -1 0 -1 0; 0 1 -1 0 0; 0 0 1 1 -1; 0 0 0 0 1];
v_loop = [2 1 1 1 2]';
[~, co] = flux_constraints_default_options(N_loop);
for method = {'sample','hit-and-run','extreme_points','centre','central'}
  [mu, feasible] = sample_feasible_mu(N_loop, [1 5]', v_loop, co, struct('seed',1), method{1}, 2);
  assert(feasible == 1);
  dmu = N_loop' * mu;
  assert(all(dmu(:) < 0) && all(abs(dmu(:)) <= co.dmu_limit + 1e-6));
end

%% sample_feasible_mu: predefined values, the other values are sampled
N_chain = [-1 0; 1 -1; 0 1];
[~, co] = flux_constraints_default_options(N_chain);
co.dmu_fix = [-3 nan]';
[mu, feasible] = sample_feasible_mu(N_chain, [1 3]', [1 1]', co, struct('seed',1), 'sample', 20);
dmu = N_chain' * mu;
assert(feasible == 1 && max(abs(dmu(1,:) + 3)) < 1e-6 && std(dmu(2,:)) > 1);

%% sample_feasible_mu: flux cycle is thermodynamically infeasible
N_cycle = [-1 0 1; 1 -1 0; 0 1 -1];
[~, co] = flux_constraints_default_options(N_cycle);
try
  [~, feasible] = sample_feasible_mu(N_cycle, [], [1 1 1]', co, struct('seed',1), 'sample', 1);
catch
  feasible = 0;
end
assert(feasible == 0);

%% project_fluxes (2026-11-22): known fluxes without std are used (std from guess_flux_std); unknown fluxes have a weak prior
% example network: v1 + v2 = v3 = v4 + v5
v_mean = [1; nan; 2; nan; nan];
v_std  = [0.1; nan; nan; nan; nan];
v = project_fluxes(N, find(network.external), v_mean, v_std, ones(5,1));
assert(max(abs(N(internal,:) * v)) < 1e-6);
assert(v(2) > 0.5);                          % flux v3 = 2 (no std) is used
v0 = project_fluxes(N, find(network.external), v_mean, v_std, ones(5,1), struct('complete_missing_std', 0));
assert(v0(2) < 0.5);                         % before 2026-11-22: v3 ignored, v2 kept small by the prior
v1 = project_fluxes(N, find(network.external), v_mean, v_std, ones(5,1));
assert(max(abs(v1 - v)) < 1e-8);             % unique result

%% project_fluxes (2026-11-22): data with the wrong sign are ignored; v_fix is used for several flux vectors
v = project_fluxes(N, find(network.external), [1; -0.5; 1; 0.5; 0.5], [], ones(5,1));
assert(v(2) >= 0 && max(abs(N(internal,:) * v)) < 1e-6);
V = project_fluxes(N, find(network.external), [1 2; 1 2; 2 4; 1 2; 1 2], [], ones(5,2), struct, [nan; nan; nan; 0.3; nan]);
assert(max(abs(V(4,:) - 0.3)) < 1e-6);

%% project_fluxes (2026-11-22): loopless (default) removes internal cycles, keeps exchange fluxes
% A(ext) -R1-> B -R2-> C -R4-> D(ext), and R3: C -> B (loop R2/R3)
Nl = [-1 0 0 0; 1 -1 1 0; 0 1 -1 -1; 0 0 0 1];
vl = project_fluxes(Nl, [1 4], [1; 3; 2; 1], 0.1*ones(4,1), ones(4,1));
assert(max(abs(vl - [1; 1; 0; 1])) < 1e-6);
vl0 = project_fluxes(Nl, [1 4], [1; 3; 2; 1], 0.1*ones(4,1), ones(4,1), struct('loopless', 0));
assert(vl0(3) > 1);                                           % loop kept without the option

%% project_fluxes (2026-11-22): fluxes never run against known driving forces
% example network: R2: S2 -> S3; data v2 = -0.5; Keq2 = 10 and c(S2) = c(S3) = 1 -> driving force forward
vd = [1; -0.5; 0.5; 0.25; 0.25];
v = project_fluxes(N, find(network.external), vd, [], []);
assert(v(2) < -0.4);                                          % no information: data sign
keq = [nan; 10; nan; nan; nan];
v = project_fluxes(N, find(network.external), vd, [], [], struct('keq', keq, 'c_data', [nan; 1; 1; nan; nan; nan]));
assert(v(2) >= 0 && max(abs(N(internal,:) * v)) < 1e-6);
v = project_fluxes(N, find(network.external), vd, [], [], struct('keq', keq, 'c_min', [nan; 1; 0.5; nan; nan; nan], 'c_max', [nan; 2; 1; nan; nan; nan]));
assert(v(2) >= 0);                                            % sign inferred from concentration bounds
v = project_fluxes(N, find(network.external), vd, [], [], struct('keq', keq, 'c_data', [nan; 1; nan; nan; nan; nan]));
assert(v(2) < -0.4);                                          % c(S3) unknown and unbounded: no inference
v = project_fluxes(N, find(network.external), vd, [], [], struct('dmu', [nan; -1; nan; nan; nan]));
assert(v(2) >= 0);                                            % given reaction Gibbs free energy
failed = 0;
try, project_fluxes(N, find(network.external), vd, [], [], struct('dmu', [nan; -1; nan; nan; nan]), [nan; -0.5; nan; nan; nan]); catch, failed = 1; end
assert(failed == 1);                                          % fixed flux against the driving force: error

%% project_fluxes (2026-11-30): cycle pairs - in each pair, at least one flux is zero
% loop network Nl (R2: B -> C, R3: C -> B), without loop removal: R3 is set to zero (R2 = 0 would require R3 < 0)
Nl = [-1 0 0 0; 1 -1 1 0; 0 1 -1 -1; 0 0 0 1];
vc = project_fluxes(Nl, [1 4], [1; 3; 2; 1], 0.1*ones(4,1), ones(4,1), struct('loopless', 0, 'cycle_pairs', [2 3]));
assert(vc(3) == 0 && max(abs(vc - [5/3; 5/3; 0; 5/3])) < 1e-6);   % least squares: (1 + 3 + 1)/3
% parallel reactions R2, R3 (network Np below): the reaction with the smaller data value is set to zero
Np = [-1 0 0 0; 1 -1 -1 0; 0 1 1 -1; 0 0 0 1];
vc = project_fluxes(Np, [1 4], [1; 0.8; 0.2; 1], 0.1*ones(4,1), ones(4,1), struct('cycle_pairs', [2 3]));
assert(vc(3) == 0 && abs(vc(2) - vc(1)) < 1e-6 && vc(2) > 0.9);
vc = project_fluxes(Np, [1 4], [1; 0.2; 0.8; 1], 0.1*ones(4,1), ones(4,1), struct('cycle_pairs', [2 3]));
assert(vc(2) == 0 && abs(vc(3) - vc(1)) < 1e-6 && vc(3) > 0.9);
vc = project_fluxes(Np, [1 4], [1; 0.2; 0.8; 1], 0.1*ones(4,1), ones(4,1));
assert(vc(2) > 0.1 && vc(3) > 0.1);                          % without the option, both fluxes are used

%% project_fluxes (2026-11-22): small unknown fluxes are set to zero and the projection is repeated
% A(ext) -R1-> B, two parallel reactions B -> C (R2 with data, R3 unknown), C -R4-> D(ext)
Np = [-1 0 0 0; 1 -1 -1 0; 0 1 1 -1; 0 0 0 1];
v = project_fluxes(Np, [1 4], [1; 0.5; nan; 1], 0.1*[1; 1; nan; 1], ones(4,1), struct('unknown_flux_zero_tolerance', 0));
assert(v(3) > 0.3);
v = project_fluxes(Np, [1 4], [1; 0.5; nan; 1], 0.1*[1; 1; nan; 1], ones(4,1), struct('unknown_flux_zero_tolerance', 0.6));
assert(v(3) == 0 && abs(v(2) - v(1)) < 1e-6);
