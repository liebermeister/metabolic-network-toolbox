% Metabolic Network Toolbox
% Version 1.3.0 31-Oct-2026
%
% Functions for constructing, simulating, and analysing computational models of metabolism.
% Models are represented by Matlab structs. For a first example, run demo_mnt.
% For a list of common tasks, see GUIDE.md in the main folder.
%
% Data structures
%   metabolic_network   - network structure: constructing, editing, inspecting ('help metabolic_network')
%   kinetics            - rate laws ('help kinetics')
%   kinetic_data        - kinetic and thermodynamic data ('help kinetic_data')
%   state_data          - metabolite levels, fluxes, and enzyme levels ('help state_data')
%   model_and_state     - models with a reference state: load, map data ('help model_and_state')
%   model_consistency   - consistency checks of models with data: stationarity, ranges, Wegscheider, Haldane,
%                         driving forces, rate laws ('help model_consistency')
%   annotation          - conversion between BiGG and KEGG identifiers ('help annotation')
%   data_orientation    - convert data tables to the reaction orientation of a model ('help data_orientation')
%   omics_data          - omics data ('help biotable')
%
% Analysis
%   fluxes              - flux balance analysis, thermodynamic constraints, flux sampling
%   thermodynamics      - driving forces and equilibrium constants
%   simulation          - steady states and dynamic simulation
%   control_analysis    - metabolic control analysis, spectral (= frequency) response, uncertain parameters
%
% Other
%   graphics            - network graphics ('help netgraph_draw')
%   io                  - import and export: SBML, SBtab, COBRA
%   utils               - constants and version numbers
%   toolkit/provenance  - provenance of model and data files: PROVENANCE.tsv, provenance_record ('help provenance')
%   demo                - demo script
%
% Other packages required: see README.md
%
% Copyright (C) 2006-2026
% Wolfram Liebermeister <wolfram.liebermeister@gmail.com>
