function [id_mapping_file, source] = bigg_kegg_mapping_file()

% BIGG_KEGG_MAPPING_FILE Default BiGG-KEGG mapping table (shared modeling-toolkit cache, or the file in this folder)
%
% [id_mapping_file, source] = bigg_kegg_mapping_file()
%
% The mapping table is taken from the annotation data cache of the Python tool modeling-toolkit, which uses the
% same file (made from the BiGG universal reactions and metabolites; download or update it with
% "modeling-toolkit annotation-data download" or "modeling-toolkit annotation-data update"):
%   $MODELING_TOOLKIT_CACHE/annotation-data/bigg-kegg-mapping.tsv       (if the environment variable is set)
%   ~/.cache/modeling-toolkit/annotation-data/bigg-kegg-mapping.tsv     (otherwise)
% If this file does not exist, the file bigg-kegg-mapping.tsv in this folder (2023) is used (with a message,
% shown once per Matlab session).
%
% source   'cache' or 'bundled'

persistent message_shown

base = getenv('MODELING_TOOLKIT_CACHE');
if isempty(base)
  home = getenv('HOME');
  if isempty(home), home = getenv('USERPROFILE'); end
  base = fullfile(home, '.cache', 'modeling-toolkit');
end
id_mapping_file = fullfile(base, 'annotation-data', 'bigg-kegg-mapping.tsv');
source = 'cache';

if ~exist(id_mapping_file, 'file')
  if isempty(message_shown)
    fprintf('No BiGG-KEGG mapping in the modeling-toolkit cache (%s);\nusing the file of 2023 in mnt/annotation (update the cache with "modeling-toolkit annotation-data download").\n', id_mapping_file);
    message_shown = 1;
  end
  id_mapping_file = fullfile(fileparts(mfilename('fullpath')), 'bigg-kegg-mapping.tsv');
  source = 'bundled';
end
