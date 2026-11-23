% Inspect metabolic networks
%
%   find_external_metabolite
%   make_structure_matrices              - Compute the structure matrices of modular rate laws
%   network_analyse                      - Kernel, link matrix, and other structural properties of a network
%   network_check                        - Check if dimensions of network fields match the number of reactions and metabolites
%   network_biomass_reactions            - Biomass reactions of a network (field biomass_reactions, or default names)
%   network_non_enzymatic_reactions      - Non-enzymatic reactions of a network (field reaction_is_non_enzymatic: diffusion, spontaneous, pseudo reactions)
%   network_check_consistency            - Check the consistency of a network
%   network_choose_reactions_from_list   - Define a subnetwork by choosing reactions from a list
%   network_enzyme_subsets               - Determine enzyme subsets and equilibrium reactions
%   network_equilibrium_reactions
%   network_find_ext_metabolites         - Determine indices of metabolites that should be set external for consistency
%   network_find_hub_metabolites
%   network_find_metabolites             - Find the indices of metabolites by their names
%   network_find_reactions               - Find the reactions in which metabolites participate
%   network_find_reactions_by_name
%   network_find_water                   - Find metabolite index for metabolite 'water' based on possible annotations
%   network_find_protons                 - Find metabolite indices of protons (H+)
%   network_find_water_and_protons       - Metabolite indices of water and protons (not counted in standard concentration conversions)
%   network_gene_data_to_reactions       - Map data referring to genes onto reactions in a model with gene names
%   network_indices
%   network_list_allosteric              - List allosteric regulation
%   network_numbers                      - Numbers of reactions, metabolites, and allosteric parameters
%   network_print_conservation_relations - Print conservation relations
%   print_metabolite                     - Output the name of a metabolite and in which reactions it is involved
%   print_parameter                      - Formatted output for parameters
