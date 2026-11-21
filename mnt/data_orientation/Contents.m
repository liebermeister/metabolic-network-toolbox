% Conversion of data tables to the reaction orientation of a model
%
% Data tables (SBtab) can state the orientation of their reactions by reaction formulas (columns
% !ReactionFormula and !ReactionFormula:Identifiers:kegg.compound), by reaction annotations with
% orientation (column !Reaction:Identifiers:kegg.reaction or bigg.reaction with entries like
% ["R01068","orientation-reversed"], SBtab 1.1 and 1.2), or by the table attribute
% ReactionOrientation. Before data are mapped to a model, the values are converted to the
% reaction orientation of the model: fluxes and Gibbs free energies change their sign,
% equilibrium constants are inverted, forward and reverse kcat values are exchanged, etc.
% (table quantity_orientation_dependence.tsv in this folder).
%
%   sbtab_orient_data_files                - Convert the data in SBtab files (saved in new files)
%   sbtab_orient_data_table                - Convert one SBtab table
%   sbtab_reaction_orientation             - Orientation of each table row (from formulas, reaction annotations, or the table attribute)
%   mnt_reaction_kegg_orientation          - Orientation of the model reactions relative to their KEGG reactions (from formulas and KEGG equations)
%   kegg_reaction_equations.tsv            - KEGG reaction equations (copy of the SBtab toolkit cache; the cache itself is read as well)
%   network_reaction_formulas              - Reaction formulas of a network (model compound ids and KEGG ids)
%   sbtab_add_reaction_orientation_columns - Add formulas and the attribute ReactionOrientation to the tables in a data file
%
% Needs the SBtab toolbox with sbtab_table_n_rows and sbtab_table_set_column
