function [ok, ind_violated] = mnt_check_value_ranges(x, lower, upper, sign_constraint)

% [ok, ind_violated] = mnt_check_value_ranges(x, lower, upper, sign_constraint)
%
% Check whether the values x lie within [lower, upper] (vectors or scalars; [] or nan: no bound)
% sign_constraint  'positive' (x > 0, for multiplicative quantities such as kcat, KM, Keq),
%                  'nonnegative' (x >= 0, for concentrations and enzyme concentrations), or '' (default)
% NaN values in x are ignored.

eval(default('lower','[]','upper','[]','sign_constraint','''''' ));

if isempty(lower), lower = -inf; end
if isempty(upper), upper =  inf; end
lower(isnan(lower)) = -inf;
upper(isnan(upper)) =  inf;
tol = 10^-9;
ind_violated = (x < lower - tol * abs(lower)) | (x > upper + tol * abs(upper));
switch sign_constraint
  case 'positive',    ind_violated = ind_violated | x <= 0;
  case 'nonnegative', ind_violated = ind_violated | x < 0;
end
ind_violated(isnan(x)) = false;
ok = ~any(ind_violated(:));
