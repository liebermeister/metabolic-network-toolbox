function result = RT(temperature)

% result = RT(temperature)
%
% RT (gas constant times temperature) in kJ/mol
%
% temperature  (optional) temperature in K: result = R * temperature
%              without argument: the value set with RT_setting (user option, e.g. from a workflow
%              Config table), otherwise R * 298.15 K
%
% R = 0.0083144626 kJ/(mol K) (ncsp_constants; same value as in the Python tools: modeling-toolkit,
% parameter balancing)
%
% See also RT_setting, ncsp_constants

if exist('temperature','var') && ~isempty(temperature)
  constants = ncsp_constants;
  result = temperature * constants.R;
else
  result = RT_setting;
end
