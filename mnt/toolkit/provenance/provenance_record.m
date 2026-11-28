function provenance_record(files, made_by, inputs, options)

% PROVENANCE_RECORD Record how files were made, in the file PROVENANCE.tsv of their folder
%
% provenance_record(files, made_by, inputs, options)
%
% Adds a row to the file PROVENANCE.tsv in the folder of the files (created if missing); an existing
% row for the same files is replaced. Convention: SBtab specification, section "The SBtab toolkit",
% subsection "Provenance" (and 'help provenance'). Checking, tracing, regeneration order: command
% "modeling-toolkit provenance check|trace|order" of the Python package modeling-toolkit.
%
%   files     file name (full path) or cell array of file names, all in the same folder
%   made_by   script that wrote the files (full path; usually [mfilename('fullpath') '.m']), or '' (default)
%   inputs    cell array of input files (full paths), [] for none. Entries starting with '[' (files of other
%             packages, e.g. '[mnt]/mnt/annotation/bigg-kegg-mapping.tsv'), '~' or 'http' are kept as they are;
%             entries with wildcards are allowed
%   options   struct with optional fields
%     .kind       'generated' (default), 'original', 'manual', 'copy' or 'archived'
%     .arguments  arguments of the script, shown as "script (arguments)", e.g. 'variant = ''standard''' ['']
%     .source     origin of an original file (reference, URL, download date) ['']
%     .comment    free text ['']
%     .date       date (YYYY-MM-DD) [today]
%
% Paths are written relative to the folder of PROVENANCE.tsv. Example:
%   mnt_save_model_and_state(outfile, network, v, c, keq);
%   provenance_record(strcat(outfile, {'.tsv','.mat','.xml'}), [mfilename('fullpath') '.m'], {network_file, data_file});

if ~exist('made_by', 'var') || isempty(made_by), made_by = ''; end
if ~exist('inputs', 'var') || isempty(inputs),   inputs = {};   end
if ~exist('options', 'var'), options = struct; end
if ischar(files),  files = {files};   end
if ischar(inputs), inputs = {inputs}; end

defaults = struct('kind', 'generated', 'arguments', '', 'source', '', 'comment', '', 'date', datestr(now, 'yyyy-mm-dd'));
fn = fieldnames(defaults);
for it = 1:length(fn)
  if ~isfield(options, fn{it}) || isempty(options.(fn{it})), options.(fn{it}) = defaults.(fn{it}); end
end
if ~any(strcmp(options.kind, {'generated', 'original', 'manual', 'copy', 'archived'}))
  error('Unknown kind ''%s''', options.kind);
end

folder = fileparts(absolute_path(files{1}));
names = cell(size(files));
for it = 1:length(files)
  [f, name, ext] = fileparts(absolute_path(files{it}));
  if ~strcmp(f, folder), error('All files must be in the same folder (%s, %s)', folder, f); end
  names{it} = [name ext];
end

made_by_rel = relative_entry(made_by, folder);
if ~isempty(options.arguments), made_by_rel = sprintf('%s (%s)', made_by_rel, options.arguments); end
inputs_rel = cellfun(@(x) relative_entry(x, folder), inputs(:)', 'UniformOutput', false);

row = {strjoin(names(:)', '; '), options.kind, made_by_rel, strjoin(inputs_rel, '; '), options.source, options.date, options.comment};
row = cellfun(@(x) strrep(strrep(x, sprintf('\t'), ' '), sprintf('\n'), ' '), row, 'UniformOutput', false);

% read existing file, replace or append the row
prov_file = fullfile(folder, 'PROVENANCE.tsv');
header = {'!!!SBtab Document=''Provenance'' SBtabVersion=''1.1''', ...
          '!!SBtab TableID=''Provenance'' TableType=''Provenance'' TableName=''Provenance of the files in this folder'' Convention=''modeling-toolkit provenance''', ...
          strjoin({'!File', '!Kind', '!MadeBy', '!Inputs', '!Source', '!Date', '!Comment'}, sprintf('\t'))};
lines = {};
if exist(prov_file, 'file')
  lines = strsplit(fileread(prov_file), {sprintf('\r\n'), sprintf('\n')}, 'CollapseDelimiters', false);
  lines = lines(~cellfun(@isempty, lines));
  data_lines = lines(~strncmp(lines, '!', 1));
  header_lines = lines(strncmp(lines, '!', 1));
  if ~isempty(header_lines), header = header_lines; end
else
  data_lines = {};
end
new_line = strjoin(row, sprintf('\t'));
replaced = 0;
for it = 1:length(data_lines)
  fields = strsplit(data_lines{it}, sprintf('\t'), 'CollapseDelimiters', false);
  if strcmp(strtrim(fields{1}), row{1})
    data_lines{it} = new_line;
    replaced = 1;
  end
end
if ~replaced, data_lines{end+1} = new_line; end

fid = fopen(prov_file, 'w');
if fid < 0, error('Cannot write %s', prov_file); end
fprintf(fid, '%s\n', header{:}, data_lines{:});
fclose(fid);


% -----------------------------------------------------------

function p = absolute_path(p)
if ~(strncmp(p, '/', 1) || (length(p) > 1 && p(2) == ':'))
  p = fullfile(pwd, p);
end
p = char(java.io.File(p).getCanonicalPath());   % removes '..', '.' and symbolic links in the folder names


function r = relative_entry(p, folder)
% path relative to folder; package paths [name]/..., ~/..., URLs and empty strings are kept
if isempty(p) || strncmp(p, '[', 1) || strncmp(p, '~', 1) || strncmp(p, 'http', 4)
  r = p;
  return
end
wildcard = any(ismember('*?', p));
if wildcard
  % canonicalise only the folder part without wildcards
  parts = strsplit(p, '/');
  first = find(cellfun(@(x) any(ismember('*?', x)), parts), 1);
  base = absolute_path(strjoin(parts(1:first-1), '/'));
  p = strjoin([{base}, parts(first:end)], '/');
else
  p = absolute_path(p);
end
a = strsplit(folder, filesep);
b = strsplit(p, filesep);
n = 0;
while n < min(length(a), length(b)) && strcmp(a{n+1}, b{n+1})
  n = n + 1;
end
r = strjoin([repmat({'..'}, 1, length(a) - n), b(n+1:end)], '/');
if isempty(r), r = '.'; end
