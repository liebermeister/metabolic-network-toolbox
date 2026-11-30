function [v_projected, ind_non_orthogonal, v_projected_std] = project_fluxes(N, ind_ext, v_mean, v_std, v_sign, pars, v_fix);

% PROJECT_FLUXES Project fluxes to the stationary subspace
%
% [v_projected, ind_non_orthogonal, v_projected_std] = project_fluxes(N, ind_ext, v_mean, v_std, v_sign, pars, v_fix)
%
% project fluxes to stationary subspace (different methods)
%
% pars.ext_sign:          vector of signs of external metabolite production (for constraints)
%                         0 or nan means that no constraint is given
% pars.method:            'simple', 'one_norm', 'lasso', 'euclidean', 'thermo_correct',
% pars.prior_for_unknown_fluxes: (flag, default 1 since 2026-11-22, before 0) in method 'euclidean', use a weak
%                         prior for unknown fluxes (normal, mean 0, std 100 times the mean std of the known fluxes);
%                         without it, unknown fluxes are unpenalized and unbounded, the projection may be non-unique
%                         (solver-dependent) or fail (unbounded problem)
% pars.complete_missing_std: (flag, default 1 since 2026-11-22) known fluxes (finite v_mean) whose v_std is missing
%                         (nan) or not positive get the std of guess_flux_std (as when v_std is not given at all);
%                         before, such fluxes were treated as unknown (their values were ignored)
% pars.unknown_flux_zero_tolerance: (default 1e-4, since 2026-11-22) unknown fluxes (no data) whose projected value
%                         is below this fraction of max |v| (e.g. tiny values in free modes caused by the weak prior)
%                         are set to zero, and the projection is repeated with these fluxes fixed at zero
% pars.loopless:          (flag, default 1 since 2026-11-22) remove internal flux cycles (loops) from the result:
%                         the fluxes of all reactions involving external metabolites (and fixed fluxes) are kept,
%                         and the sum of absolute internal fluxes is minimized under the same flux signs
%                         (CycleFreeFlux, Desouki et al. 2015); the result contains no thermodynamically infeasible loops
% pars.cycle_pairs:       (n x 2 matrix of reaction indices, default [], since 2026-11-30; method 'euclidean')
%                         pairs of reactions that form a cycle (e.g. a kinase and a phosphatase, PFK and FBP, or two
%                         isoenzymes with different cofactors): in each pair, at least one of the two fluxes must be
%                         zero. Decision for each pair separately (1 + 2n + 1 projections instead of 2^n): (1) projection
%                         without these constraints; pairs in which one flux is already zero keep this zero; (2) for
%                         each remaining pair, two projections, with the first or the second flux set to zero (all
%                         other pairs unconstrained); the zero with the smaller objective (weighted sum of squared
%                         deviations from the data) is chosen (if only one is feasible, that one); (3) final projection
%                         with all chosen zeros. If the final projection is infeasible (the separate decisions do not
%                         fit together), an error is raised. pars.verbose: the decisions are printed.
% Driving forces (since 2026-11-22): fluxes never run against known driving forces. Known forces are given by
% pars.dmu (reaction Gibbs free energies, vector, nan: unknown; sign(v) = -sign(dmu)) or are inferred from
% pars.keq (equilibrium constants, nan: unknown) together with metabolite concentrations pars.c_data (nan: unknown)
% and/or bounds pars.c_min, pars.c_max (all in the same concentration unit as keq): the driving force
% theta = ln keq - N' * ln c is known in sign if it has the same sign for all concentrations within data/bounds
% (unknown concentrations without bounds are unbounded). Inferred signs override contradicting v_sign entries
% (warning); a contradicting v_fix is an error. For several flux vectors, c_data, c_min, c_max, dmu may be matrices.
% pars.remove_eba_cycles: (flag) if set to 1, a matrix pars.C of eba-cycles has to be provided
% pars.vmax               default inf
% pars.dilution_flux      default []; if given, the balance equation for each internal metabolite
%                         must not yield 0, but this dilution flux; in models with moiety conservation,
%                         a stationary flux will be impossible
% option 'thermo_correct' requires par.network
%
% All Matlab code that projects flux data to stationary fluxes should call this function (directly or through
% thin wrappers such as mb_project_fluxes), so that the procedure is defined in one place.
%
% See also: fba, eba_feasible, guess_flux_std

if sum(isfinite(v_mean))==0
  error('Flux vector does not contain any finite values');
else
  if norm(v_mean(isfinite(v_mean)))==0
    error('Flux vector does not contain any non-zero values');
  end
end

eval(default('pars','struct','v_std','[]','v_sign','[]','v_fix','[]'));

if isfield(pars,'ext_sign')
  pars.ext_sign(pars.ext_sign==0) = nan;
else
  pars.ext_sign = nan * v_mean;
end

% changed 2026-11-22: prior_for_unknown_fluxes default 1 (before 0); new option complete_missing_std (default 1)
pars_default = struct('C', nan, 'dilution_flux',0, 'prior_for_unknown_fluxes',1, 'complete_missing_std',1);
pars = join_struct(pars_default,pars);

ind_finite        = find(isfinite(v_mean));

if size(v_mean,2)>1
  for it = 1:size(v_mean,2)
    if length(v_std), vv1 = v_std(:,it); else vv1 = []; end
    if length(v_sign), vv2 = v_sign(:,it); else vv2 = []; end
    % changed 2026-11-22: v_fix is passed on (before, it was ignored for several flux vectors)
    if isempty(v_fix), vv3 = []; elseif size(v_fix,2)>1, vv3 = v_fix(:,it); else vv3 = v_fix; end
    pars_it = pars;
    for fn = {'c_data','c_min','c_max','dmu','keq'}
      if isfield(pars_it, fn{1}) && size(pars_it.(fn{1}),2) > 1, pars_it.(fn{1}) = pars_it.(fn{1})(:,it); end
    end
    [v_projected(:,it),~,v_projected_std(:,it)] = project_fluxes(N, ind_ext, v_mean(:,it), vv1, vv2, pars_it, vv3);
  end
  return
end

default_pars = struct('method','euclidean','ind_ignore',[],'remove_eba_cycles',0,'verbose',0,'vmax',inf, ...
                      'loopless', 1, 'unknown_flux_zero_tolerance', 1e-4, 'cycle_pairs', [], ...
                      'keq', [], 'c_data', [], 'c_min', [], 'c_max', [], 'dmu', []);
pars         = join_struct(default_pars,pars);

if isempty(v_std),  v_std  = guess_flux_std(v_mean); end
if pars.complete_missing_std
  ind_no_std = find(isfinite(v_mean) & ~(v_std > 0));
  if length(ind_no_std)
    v_std_guess = guess_flux_std(v_mean);
    v_std(ind_no_std) = v_std_guess(ind_no_std);
  end
end
if isempty(v_sign), v_sign = nan * v_mean; end
if isempty(v_fix),  v_fix  = nan * v_mean; end

% flux signs required by known driving forces (added 2026-11-22)
external_flag          = zeros(size(N,1),1);
external_flag(ind_ext) = 1;
df_sign = project_fluxes_driving_force_signs(N, pars);
ind_df  = find(df_sign ~= 0);
ind_conflict_fix = ind_df(isfinite(v_fix(ind_df)) & v_fix(ind_df) .* df_sign(ind_df) < 0);
if length(ind_conflict_fix)
  error(sprintf('project_fluxes: fixed fluxes run against known driving forces (reactions %s)', num2str(ind_conflict_fix')));
end
ind_conflict = ind_df(isfinite(v_sign(ind_df)) & v_sign(ind_df) ~= 0 & v_sign(ind_df) ~= df_sign(ind_df));
if length(ind_conflict)
  warning(sprintf('project_fluxes: flux signs of reactions %s contradict known driving forces; the driving forces are used', num2str(ind_conflict')));
end
ind_set = ind_df(~(isfinite(v_sign(ind_df)) & v_sign(ind_df) == 0));   % a required zero flux stays zero
v_sign(ind_set) = df_sign(ind_set);

% make sure that reference fluxes respect zero flux and sign constraints

v_mean(v_sign == 0 )           = 0;
v_fix( v_sign == 0 )           = 0;
% changed 2026-11-22: data with the wrong sign are treated as unknown (before, the condition
% find(v_mean.*v_sign)<0 was never true, so these data were used)
v_std( v_mean.*v_sign<0) = nan;
v_mean(v_mean.*v_sign<0) = nan;

external          = zeros(size(N,1),1);
external(ind_ext) = 1;

if pars.verbose
  display(sprintf('\n  Projecting fluxes using "%s" method', pars.method));
end

ind_non_orthogonal = [];
v_projected_std = nan * ones(size(N,2),1);

switch pars.method

  case 'simple'

    if pars.verbose, display('Simple projection - flux sign constraints are ignored'); end
    network.N                 = N;
    network.external          = zeros(size(N,1),1);
    network.external(ind_ext) = 1;
    v_projected               = mnt_make_fluxes_stationary(network,v_mean);

  case 'one_norm'

    if pars.verbose, display('One-norm projection');end
    [nm,nr] = size(N);
    A = N(external == 0,:);
    b = zeros(size(A,1),1);
    if sum(isfinite(pars.ext_sign))
      ind_ext_sign = find(isfinite(pars.ext_sign));
      A  = [ A; ...
             - diag(pars.ext_sign(ind_ext_sign)) * N(ind_ext(ind_ext_sign),:)];
      b  = [ b; ...
             zeros(length(ind_ext_sign),1);];
    end
    lb = v_mean(ind_finite)-v_std(ind_finite);
    ub = v_mean(ind_finite)+v_std(ind_finite);
    v_projected = my_lp_one_norm(A,b,lb,ub,100000);

  case 'lasso'  %% lasso regression

    if pars.verbose, display('Lasso regression');end
    v_cov_inv  = diag(1./v_std(ind_finite).^2);
    if exist('external','var'), Nint = N(find(external ==0),:); end
    K = null(full(Nint));
    if pars.verbose, display('Running lasso regression, this can take a while');end
    rho_mean = lasso( sqrt(v_cov_inv)* K(ind_finite,:), v_mean(ind_finite),0.1);%,10^-2,10^-1)
    v_projected = K * rho_mean;

  case 'euclidean'  %% two-norm regression with constraints

    if pars.verbose, display('Euclidean projection');end

    %% update v_sign and v_fix
    v_sign(v_fix==0) = 0;
    v_sign(v_fix>0)  = 1;
    v_sign(v_fix<0)  = -1;
    v_fix(v_sign==0) = 0;

    if sum(v_fix(v_sign>0) == 0) + sum(v_fix(v_sign<0) == 0)
      error('contradicting constraints');
    end

    ind_isnan = find(isnan(v_mean.*v_std));
    v_std_inv = 1./v_std;
    v_mean(ind_isnan)    = 0;

    if pars.prior_for_unknown_fluxes
      %% use broad prior for unknown fluxes, centred around 0
      v_std_inv(ind_isnan) = 1/mean(100 * v_std,'omitnan');
    else
      v_std_inv(ind_isnan) = 0;
    end

    M   = diag(v_std_inv.^2);
    m   = - M * v_mean;
    Nint= N(find(external ==0),:);
    A   = [];
    b   = [];
    if sum(isfinite(pars.ext_sign))
      ind_ext_sign = find(isfinite(pars.ext_sign));
      A  = [ A; ...
             - diag(pars.ext_sign(ind_ext_sign)) * N(ind_ext(ind_ext_sign),:)];
      b  = [ b; ...
             zeros(length(ind_ext_sign),1);];
    end
    Aeq = eye(length(v_mean));
    Aeq = Aeq(isfinite(v_fix),:);
    Aeq = [full(Nint); ...
           Aeq];
    beq = [pars.dilution_flux * ones(size(Nint,1),1);...
           v_fix(isfinite(v_fix))];
    lb = - pars.vmax * ones(size(v_mean));
    ub =   pars.vmax * ones(size(v_mean));
    lb(v_sign>0) = 0;
    ub(v_sign<0) = 0;

    opt = optimset('Display','off','Algorithm','interior-point-convex'); % 'active-set'
    [v_projected,dum,exitflag] = qp_solve(M,m,A,b,Aeq,beq,lb,ub,[],opt);

    if exitflag <0
      if exitflag ==-2
        error('No feasible flux distribution found');
      else
        exitflag
        error('Error in quadprog');
      end
    end

    % cycle pairs: at least one flux of each pair is zero (added 2026-11-30; see pars.cycle_pairs above)
    if ~isempty(pars.cycle_pairs)
      [lb, ub] = project_fluxes_cycle_pairs(pars.cycle_pairs, v_projected, dum, M, m, A, b, Aeq, beq, lb, ub, opt, pars.verbose);
      [v_projected,dum,exitflag] = qp_solve(M,m,A,b,Aeq,beq,lb,ub,[],opt);
      if exitflag <= 0
        error('project_fluxes: no feasible flux distribution with the zero fluxes chosen for the cycle pairs (the separate decisions for the pairs do not fit together)');
      end
    end

    Kernel_of_Aeq = null(Aeq); % Kern(Aeq);
    P = Kernel_of_Aeq * Kernel_of_Aeq'; % Projector on Kern(Aeq);
    v_projected_std = 1./sqrt(diag(P'*M*P));

    % negligible unknown fluxes -> zero, then repeat the projection, until no new negligible fluxes appear
    % (added 2026-11-22; fixing some fluxes at zero can make others negligible). The fluxes are set to zero by
    % their bounds (lb = ub = 0); if the solver fails in a repeat, the last solution is kept (warning).
    if pars.unknown_flux_zero_tolerance > 0
      ind_unknown = ind_isnan(~isfinite(v_fix(ind_isnan)));
      for it_repeat = 1:length(ind_unknown)
        ind_small = ind_unknown(v_projected(ind_unknown) ~= 0 & ...
                    abs(v_projected(ind_unknown)) < pars.unknown_flux_zero_tolerance * max(abs(v_projected)));
        if isempty(ind_small), break; end
        if pars.verbose, display(sprintf('  Setting %d negligible unknown fluxes to zero and repeating the projection', length(ind_small))); end
        lb2 = lb; ub2 = ub; lb2(ind_small) = 0; ub2(ind_small) = 0;
        try
          [v_new,dum,exitflag2] = qp_solve(M,m,A,b,Aeq,beq,lb2,ub2,[],opt);
        catch err
          exitflag2 = -100;
        end
        if exitflag2 <= 0
          warning('project_fluxes: repeated projection with negligible unknown fluxes set to zero failed; the previous solution is kept');
          break
        end
        v_projected = v_new; lb = lb2; ub = ub2;
      end
    end

  case 'thermo_correct'

    if pars.verbose, display('Thermodynamically correct projection');end
    dd.v.mean = v_mean;
    dd.v.std  = v_std;
    [options,stm_constraints]  = flux_constraints_default_options(pars.network);
    stm_constraints.ext_sign   = nan * ones(length(ind_ext),1);
    stm_constraints.v_sign     = v_sign;
    stm_constraints.ind_ignore = pars.ind_ignore;
    v_projected               = feasible_fluxes(N,ind_ext,dd,stm_constraints);

end

v_projected(abs(v_projected)/max(abs(v_projected))<10^-8) = 0;

% remove internal loops (added 2026-11-22)
if pars.loopless
  v_projected = project_fluxes_loopless(N, external_flag, v_projected, v_fix, pars.dilution_flux, pars.verbose);
  v_projected(abs(v_projected)/max(abs(v_projected))<10^-8) = 0;
end

if pars.remove_eba_cycles
  [feasible,pars.C,ind_non_orthogonal] = eba_feasible(v_projected,N,pars.C,[],'loose');
  if ~feasible
    if pars.verbose, display('Removing unfeasible cycles');end
    v_projected = eba_make_feasible(v_projected,N,'loose',pars.C,[],'beard',ind_ext,v_sign);
  end
end

% if flux changes considerably -> notify the user
if norm(v_projected(ind_finite)-v_mean(ind_finite)) / norm(v_mean(ind_finite)) > 0.5
  display('- (project_fluxes.m): projected fluxes differ strongly from original fluxes');
  %%  display('Original fluxes / Projected fluxes');
  %%  [v_mean(ind_finite) v_projected(ind_finite)]
  %figure(1000); plot(v_mean(ind_finite),v_projected(ind_finite),'.');
  %xlabel('Given flux'); ylabel('Projected flux'); title('Flux change in project\_fluxes.m')
end


% -------------------------------------------------------------------------------------------

function [lb, ub] = project_fluxes_cycle_pairs(pairs, v0, f0, M, m, A, b, Aeq, beq, lb, ub, opt, verbose)

% For each cycle pair (row of pairs: two reaction indices), choose which flux is set to zero (bounds lb = ub = 0).
% v0, f0: projection without the pair constraints and its objective value. Decision for each pair separately,
% by comparing the projections with one of the two fluxes set to zero (other pairs unconstrained).

tol = 1e-8 * max(abs(v0));
if verbose, display(sprintf('  Cycle pairs: %d pairs, at least one flux of each pair set to zero', size(pairs,1))); end
for it = 1:size(pairs,1)
  ind = pairs(it,:);
  is_zero = abs(v0(ind)) <= tol;
  if any(is_zero)
    % already one zero in the unconstrained projection: keep it
    k = ind(find(is_zero,1));
    if verbose, display(sprintf('    pair %d (reactions %d, %d): flux of reaction %d already zero', it, ind(1), ind(2), k)); end
  else
    f = inf(1,2);
    for j = 1:2
      lb2 = lb; ub2 = ub; lb2(ind(j)) = 0; ub2(ind(j)) = 0;
      try
        [~, fval, exitflag] = qp_solve(M,m,A,b,Aeq,beq,lb2,ub2,[],opt);
        if exitflag > 0, f(j) = fval; end
      catch err
      end
    end
    if all(isinf(f))
      error(sprintf('project_fluxes: cycle pair %d (reactions %d, %d): no feasible projection with either flux set to zero', it, ind(1), ind(2)));
    end
    [~, j] = min(f);
    k = ind(j);
    if verbose, display(sprintf('    pair %d (reactions %d, %d): reaction %d set to zero (objective increase %g / %g; unconstrained %g)', ...
                                it, ind(1), ind(2), k, f(1) - f0, f(2) - f0, f0)); end
  end
  lb(k) = 0; ub(k) = 0;
end


% -------------------------------------------------------------------------------------------

function df_sign = project_fluxes_driving_force_signs(N, pars)

% signs of known driving forces (+1 forward, -1 backward, 0 unknown) from pars.dmu, or from pars.keq with
% concentration data (pars.c_data) and bounds (pars.c_min, pars.c_max)

[nm, nr] = size(N);
df_sign  = zeros(nr,1);
if length(pars.dmu)
  dmu = pars.dmu(:);
  ind = find(isfinite(dmu) & dmu ~= 0);
  df_sign(ind) = -sign(dmu(ind));
end
if length(pars.keq)
  x_min = -inf(nm,1); x_max = inf(nm,1);
  if length(pars.c_min), x_min = max(x_min, log(pars.c_min(:))); end
  if length(pars.c_max), x_max = min(x_max, log(pars.c_max(:))); end
  if length(pars.c_data)
    ind = find(isfinite(pars.c_data(:)) & pars.c_data(:) > 0);
    x_min(ind) = log(pars.c_data(ind)); x_max(ind) = log(pars.c_data(ind));
  end
  x_min(~isfinite(x_min)) = -1e10; x_max(~isfinite(x_max)) = 1e10;   % avoid 0 * inf
  Np = full(max(N,0)); Nn = full(min(N,0));
  lnkeq     = log(pars.keq(:));
  theta_min = lnkeq - (Np' * x_max + Nn' * x_min);
  theta_max = lnkeq - (Np' * x_min + Nn' * x_max);
  ind_f = find(isfinite(lnkeq) & theta_min > 0 & theta_min < 1e9);
  ind_b = find(isfinite(lnkeq) & theta_max < 0 & theta_max > -1e9);
  df_sign(ind_f) = 1;
  df_sign(ind_b) = -1;
end


% -------------------------------------------------------------------------------------------

function v = project_fluxes_loopless(N, external, v, v_fix, dilution_flux, verbose)

% remove internal loops (CycleFreeFlux, Desouki et al. 2015): keep the fluxes of reactions involving external
% metabolites and fixed fluxes, keep flux signs (|v_i| may only decrease), minimize sum |v_i|

ind_bound = find(any(N(external==1,:) ~= 0, 1));
lb = min(0, v); ub = max(0, v);
lb(ind_bound) = v(ind_bound); ub(ind_bound) = v(ind_bound);
ind_fix = find(isfinite(v_fix));
lb(ind_fix) = v(ind_fix); ub(ind_fix) = v(ind_fix);
Nint = full(N(external==0,:));
beq  = Nint * v;     % stationarity as in the projected fluxes (zero, or dilution fluxes)
% reduced problem: only free fluxes (lb < ub); fixed fluxes are substituted, rows without free fluxes are dropped
% (changed 2026-11-22: quadprog failed in postsolve when variables or constraints were trivial)
ind_free = find(ub - lb > 1e-12 * max(abs(v)));
if isempty(ind_free), return; end
ind_fixed_all = setdiff(1:length(v), ind_free);
A_free = Nint(:, ind_free);
b_free = beq - Nint(:, ind_fixed_all) * v(ind_fixed_all);
ind_rows = find(any(A_free ~= 0, 2));
A_free = A_free(ind_rows,:); b_free = b_free(ind_rows);
if size(A_free,1) > 0
  % remove linearly dependent rows (they can also trouble the presolve)
  [~, R, E] = qr(A_free', 0);
  if min(size(R)) > 1, rk = sum(abs(diag(R)) > 1e-10 * abs(R(1,1))); else rk = double(any(R(:))); end
  keep = sort(E(1:rk)); A_free = A_free(keep,:); b_free = b_free(keep);
end
% linear objective sum(sign(v) .* x) plus a tiny quadratic term (unique solution; a cycle conformal to x would
% still lower the objective, so the optimum is loopless); solved with quadprog (as the euclidean projection)
epsilon = 1e-6 / max(abs(v));
opt  = optimset('Display','off','Algorithm','interior-point-convex');
try
  [x_new, ~, exitflag] = qp_solve(epsilon * eye(length(ind_free)), sign(v(ind_free)), [], [], A_free, b_free, lb(ind_free), ub(ind_free), [], opt);
catch err
  exitflag = -100;
end
if exitflag > 0
  v_new = v; v_new(ind_free) = x_new;
  if verbose && norm(v_new - v) > 1e-8 * norm(v), display('  Internal loops removed from the projected fluxes'); end
  v = v_new;
else
  warning('project_fluxes: removal of internal loops failed; fluxes are returned without this step');
end
