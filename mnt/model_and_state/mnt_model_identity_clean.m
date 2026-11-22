function identity = mnt_model_identity_clean(identity)

% identity = mnt_model_identity_clean(identity)
%
% Identity of a model file (see mnt_save_model_and_state, option identity): struct with string fields
% (Model, ModelVariant, ReferenceState, ReferenceStateVariant, Description, ...). Empty fields are
% removed, numbers converted to strings, quotes removed (they would end the SBtab attribute value).

if isempty(identity), identity = struct; return; end
if ~isstruct(identity), error('identity must be a struct'); end
fn = fieldnames(identity);
for it = 1:length(fn)
  value = identity.(fn{it});
  if isnumeric(value) || islogical(value), value = num2str(value); end
  if ~ischar(value) && ~isstring(value), error('identity.%s must be a string', fn{it}); end
  value = strrep(char(value), '''', '');
  if isempty(value)
    identity = rmfield(identity, fn{it});
  else
    identity.(fn{it}) = value;
  end
end
