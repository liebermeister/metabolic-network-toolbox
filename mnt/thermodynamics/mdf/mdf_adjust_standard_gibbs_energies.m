function [dg0, c, A, info] = mdf_adjust_standard_gibbs_energies(N, v, dg0_mean, dg0_cov_sqrt, c_min, c_max, options)

% MDF_ADJUST_STANDARD_GIBBS_ENERGIES Minimal adjustment of uncertain standard Gibbs free energies of reaction to make a flux distribution thermodynamically feasible, with a given driving force
%
% [dg0, c, A, info] = mdf_adjust_standard_gibbs_energies(N, v, dg0_mean, dg0_cov_sqrt, c_min, c_max, options)
%
% Standard Gibbs free energies of reaction (e.g. eQuilibrator estimates) are given with uncertainties:
%   dg0 = dg0_mean + Q * m,   ||m||_2^2 <= chi2inv(alpha, q)
% (Q = dg0_cov_sqrt, a square root of the covariance matrix, nr x q; m: q standardised deviations;
% the same uncertainty model as the MDF in Corrao et al. 2025). The function solves two problems
% (second-order cone programs, coneprog):
%
%   1. MDF with uncertain dg0: maximise B such that all active reactions have driving forces
%      -sign(v_j) * dg_j >= B, with dg = dg0 + RT * N' * ln(c / 1 M) and c_min <= c <= c_max
%      -> B_max (the MDF that can be reached within the uncertainties)
%   2. minimal adjustment: minimise ||m||_2 such that all active reactions have driving forces
%      >= B_target = min(B_max, options.target_driving_force)
%
% Inputs
%   N             stoichiometric matrix (nm x nr; the same reactions as dg0_mean)
%   v             flux vector (nr x 1); reactions with |v| <= options.flux_tolerance are not constrained
%   dg0_mean      standard Gibbs free energies of reaction (kJ/mol, standard concentration 1 M)
%   dg0_cov_sqrt  nr x q matrix Q with covariance Q * Q' (rows of zeros: dg0 fixed)
%   c_min, c_max  concentration bounds in mM (equal values: fixed concentrations)
%   options       struct with optional fields (defaults in brackets):
%     .alpha                 confidence level of the uncertainty region [0.95]
%     .target_driving_force  driving force (kJ/mol) required in problem 2; [] or Inf: B_max [Inf]
%     .RT                    RT in kJ/mol [RT()]
%     .flux_tolerance        [1e-9 * max(abs(v))]
%
% Outputs
%   dg0    adjusted standard Gibbs free energies of reaction (kJ/mol, 1 M)
%   c      concentrations (mM) of the solution of problem 2
%   A      driving forces along the fluxes, -sign(v) .* dg (kJ/mol; NaN for inactive reactions)
%   info   struct with fields B_max, B_target, m (standardised deviations), norm_m, radius
%          (sqrt(chi2inv(alpha, q))), exitflag (problems 1 and 2)
%
% Requires the Optimization Toolbox (coneprog, R2020b or later).
%
% See also: mdf

if ~exist('options', 'var') || isempty(options), options = struct; end
[nm, nr] = size(N);
v = v(:); dg0_mean = dg0_mean(:); c_min = c_min(:); c_max = c_max(:);
defaults = struct('alpha', 0.95, 'target_driving_force', Inf, 'RT', RT(), 'flux_tolerance', 1e-9 * max(abs(v)));
options = join_struct(defaults, options);
if isempty(options.target_driving_force), options.target_driving_force = Inf; end

Q = dg0_cov_sqrt;
q = size(Q, 2);
radius = sqrt(2 * gammaincinv(options.alpha, q / 2));   % = sqrt(chi2inv(alpha, q)), without the Statistics Toolbox
active = find(abs(v) > options.flux_tolerance);
s = sign(v(active));
na = length(active);

% variables: x = ln(c / 1 M) (nm), m (q), B or t (1)
lx_min = log(c_min / 1000); lx_max = log(c_max / 1000);
ind_x = 1:nm; ind_m = nm + (1:q); ind_b = nm + q + 1; nvar = ind_b;
lb = -inf(nvar, 1); ub = inf(nvar, 1);
lb(ind_x) = lx_min; ub(ind_x) = lx_max;

% driving force constraints: s_j * (dg0_mean_j + Q_j m + RT N_j' x) + B <= 0
Aineq = zeros(na, nvar);
Aineq(:, ind_x) = s .* (options.RT * N(:, active)');
Aineq(:, ind_m) = s .* Q(active, :);
bineq = -s .* dg0_mean(active);

opt = optimoptions('coneprog', 'Display', 'off', 'OptimalityTolerance', 1e-8, 'ConstraintTolerance', 1e-8);
cone_radius = secondordercone(sparse_rows(ind_m, nvar), zeros(q, 1), zeros(nvar, 1), -radius);

% problem 1: maximise B
A1 = Aineq; A1(:, ind_b) = 1;
f1 = zeros(nvar, 1); f1(ind_b) = -1;
lb(ind_b) = -1e4; ub(ind_b) = 1e4;
[y1, ~, exitflag1] = coneprog(f1, cone_radius, A1, bineq, [], [], lb, ub, opt);
if exitflag1 <= 0, error('mdf_adjust_standard_gibbs_energies: MDF problem not solved (exitflag %d)', exitflag1); end
% MDF: smallest driving force of the solution (more accurate than the solver's value of B)
dg_1  = dg0_mean(active) + Q(active, :) * y1(ind_m) + options.RT * N(:, active)' * y1(ind_x);
B_max = min(-s .* dg_1);
B_target = min(B_max, options.target_driving_force);

% problem 2: minimise t = ||m|| with driving forces >= B_target (slightly relaxed for numerical safety)
B_req = B_target - 1e-4 * max(1, abs(B_target));
f2 = zeros(nvar, 1); f2(ind_b) = 1;
d = zeros(nvar, 1); d(ind_b) = 1;
cone_norm = secondordercone(sparse_rows(ind_m, nvar), zeros(q, 1), d, 0);
lb(ind_b) = 0; ub(ind_b) = radius;
A2 = Aineq; b2 = bineq - B_req;
opt2 = optimoptions('coneprog', 'Display', 'off');   % default tolerances (the target may lie on the boundary)
[y2, ~, exitflag2] = coneprog(f2, [cone_radius, cone_norm], A2, b2, [], [], lb, ub, opt2);
if exitflag2 <= 0, error('mdf_adjust_standard_gibbs_energies: adjustment problem not solved (exitflag %d)', exitflag2); end

m   = y2(ind_m);
dg0 = dg0_mean + Q * m;
c   = 1000 * exp(y2(ind_x));
dg  = dg0 + options.RT * N' * y2(ind_x);
A   = nan(nr, 1);
A(active) = -s .* dg(active);
info = struct('B_max', B_max, 'B_target', B_target, 'm', m, 'norm_m', norm(m), 'radius', radius, ...
              'exitflag', [exitflag1, exitflag2]);


function M = sparse_rows(ind, nvar)
% selection matrix: rows = unit vectors for the variables ind
M = sparse(1:numel(ind), ind, 1, numel(ind), nvar);
