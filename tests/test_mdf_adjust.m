% Tests for mdf_adjust_standard_gibbs_energies: minimal adjustment of uncertain dg0 values

setup_test_path;
% linear pathway A -> B -> C with fixed A and C
N = [-1 0; 1 -1; 0 1]; v = [1; 1];

%% analytic minimal adjustment
[dg0, ~, A, info] = mdf_adjust_standard_gibbs_energies(N, v, [5; -2], diag([3 3]), [1; 1e-3; 1], [1; 10; 1], ...
                                                       struct('RT', 2.5, 'target_driving_force', 1));
assert(all(A >= 1 - 1e-3));
assert(abs(info.B_target - 1) < 1e-9 && info.B_max > 1);
% the sum of the dg0 values must reach -2 kJ/mol: m1 + m2 = -5/3, minimal norm for m1 = m2
assert(abs(info.norm_m - sqrt(2) * 5/6) < 1e-3);
assert(abs(sum(dg0) + 2) < 1e-3);

%% target above the reachable MDF: the MDF is used
[~, ~, A, info] = mdf_adjust_standard_gibbs_energies(N, v, [5; -2], diag([3 3]), [1; 1e-3; 1], [1; 10; 1], struct('RT', 2.5));
assert(abs(info.B_target - info.B_max) < 1e-9 && min(A) > info.B_max - 1e-3);

%% fixed dg0 (no uncertainty) and a feasible flux: no adjustment needed
[dg0, ~, A, info] = mdf_adjust_standard_gibbs_energies(N, v, [-5; -5], zeros(2, 1), [1; 1e-3; 1], [1; 10; 1], ...
                                                       struct('RT', 2.5, 'target_driving_force', 1));
assert(info.norm_m < 1e-6 && isequal(dg0, [-5; -5]) && all(A >= 1 - 1e-3));

%% mdf (no uncertainty): analytic MDF of the linear pathway, larger than 1 RT
RT_value = RT();
keq = exp([5; 5]);   % ln keq = 5 for both reactions; A and C fixed at 1 mM: MDF = 5 RT
opt = mdf_default_options(struct('metabolites', {{'A'; 'B'; 'C'}}, 'actions', {{'R1'; 'R2'}}, 'N', N), struct('c_min_default', 1e-6, 'c_max_default', 1e3));
opt.c_fix = [1; nan; 1];
[~, A] = mdf(N, v, keq, opt, 0);
assert(abs(min(A) - 5 * RT_value) < 1e-2 * RT_value, sprintf('MDF %g instead of %g', min(A), 5 * RT_value));
% the same with mdf_adjust_standard_gibbs_energies (dg0 fixed): same MDF
[~, ~, A2, info] = mdf_adjust_standard_gibbs_energies(N, v, -RT_value * log(keq), zeros(2, 1), [1; 1e-6; 1], [1; 1e3; 1], struct('RT', RT_value));
assert(abs(info.B_max - 5 * RT_value) < 1e-3 * RT_value && abs(min(A2) - 5 * RT_value) < 1e-3 * RT_value, sprintf("B_max %g, min A %g, 5 RT %g", info.B_max, min(A2), 5 * RT_value));
