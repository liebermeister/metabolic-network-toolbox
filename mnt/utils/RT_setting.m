function [value, is_default] = RT_setting(new_value)

% [value, is_default] = RT_setting(new_value)
%
% User setting of RT (kJ/mol), used by RT() without argument and thus by all MNT functions (and the
% packages built on MNT) that compute RT * ln(...) or exp(-x/RT)
%
%   RT_setting(2.5)        set RT to 2.5 kJ/mol
%   RT_setting('310.15 K') set RT by a temperature (RT = R * T); also numbers > 100 are read as temperatures in K
%   RT_setting([])         back to the default R * 298.15 K
%   value = RT_setting     current value; is_default = true if no user value is set
%
% The setting holds for the Matlab session (stored with setappdata(0, ...)). Workflow functions
% (modeling-workflows) set it from the option 'RT' of their Config table and restore the previous
% value afterwards; tables written by them state the value in the attribute RT (e.g. RT='2.47896 kJ/mol').
%
% See also RT, ncsp_constants

key = 'mnt_RT_setting';
if nargin > 0
  if isempty(new_value)
    if isappdata(0, key), rmappdata(0, key); end
  else
    v = rt_value(new_value);
    if ~(isscalar(v) && isfinite(v) && v > 0)
      error('RT_setting: invalid value for RT');
    end
    setappdata(0, key, v);
  end
end

if isappdata(0, key)
  value = getappdata(0, key); is_default = false;
else
  constants = ncsp_constants;
  value = constants.R * 298.15; is_default = true;
end


% ------------------------------------------------------------

function v = rt_value(x)

constants = ncsp_constants;
if ischar(x) || isstring(x)
  x = char(x);
  number = str2double(regexp(x, '^\s*[-+0-9.eE]+', 'match', 'once'));
  if ~isempty(regexp(x, 'K\s*$', 'once'))
    v = constants.R * number;
  else
    v = number;
  end
else
  v = double(x);
end
if v > 100   % a temperature in K
  v = constants.R * v;
end
