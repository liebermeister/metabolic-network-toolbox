function mnt_check_feasibility(N, v, delta_mu, mu0, c)

% mnt_check_feasibility(N, v, delta_mu, mu0, c)
%
% check vectors for feasibility:
%   v          fluxes
%   delta_mu   reaction GFE
%   c          metabolite levels
%   mu0        GFE of formation
%
% See also: mnt_check_wegscheider, mnt_check_driving_forces, mnt_check_thermodynamic_data (elementary checks),
%           mnt_check_model_consistency

[~, violation]       = mnt_check_wegscheider(N, delta_mu);
violated_wegscheider = norm(violation);

[~, ind_against, ind_no_force] = mnt_check_driving_forces(v, delta_mu);
violated_sign_const  = sum(ind_against(:)) + sum(ind_no_force(:));

if ~isempty(mu0)
  [~, mismatch] = mnt_check_thermodynamic_data(N, struct('mu0', mu0, 'dmu', delta_mu, 'c', c));
  violated_relation_delta_mu_m0_c = sum(abs(mismatch.dmu_dmu0_c(:)) > 10^-4);
else
  violated_relation_delta_mu_m0_c = 0;
end

if violated_wegscheider + violated_sign_const +  violated_relation_delta_mu_m0_c < 10^-10
  display('  Feasibility checks are successful');
else
  violated_wegscheider
  violated_sign_const
  ( sign(delta_mu) + sign(v) ) .* double(v~=0) ;
  violated_relation_delta_mu_m0_c
end
