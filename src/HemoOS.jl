"""
HemoOS: blood-coagulation chemistry (Hockin–Mann 2002) for tumor-driven clotting.

Standard library only (LinearAlgebra; Statistics and Random when first needed). The stiff ODE solver (`radau5`) is written here and checked by the
test suite against exact solutions and a fixed-step order test.
"""
module HemoOS

using LinearAlgebra

include("fmt.jl")
include("network.jl")
include("radau.jl")
include("hockin_mann.jl")
include("sbml.jl")
include("transport.jl")
include("reduced.jl")
include("surface.jl")
include("fibrin.jl")
include("svg.jl")
include("oxygen.jl")
include("cells.jl")
include("loop.jl")
include("vesselnet.jl")
include("vesselnet3d.jl")
include("bignet.jl")
include("necrosis.jl")
include("oxygen3d.jl")
include("o2transport.jl")
include("svgfield.jl")
include("clotview.jl")
include("cellview.jl")
include("stats.jl")
include("pulsatile.jl")

export Reaction, ReactionNetwork, nspecies, rates!, rhs!, jacobian!
export radau5, radau_fixed, RadauStats
export SPECIES, TABLE, PLASMA_nM, CONSERVED
export hockin_mann, initial_conditions, simulate, thrombin, conservation, clot_time, summarize
export Vessel, TransportWork, transport_step!, patch_mask
export mean_velocity, peclet, cfl_dt, leveque_thickness
export ReducedClotting, reaction, reaction!, reaction_length, run_patch, patch_vessel
export SurfaceClotting, KINH_ATIII, wall_flux, inhibition_length, surface_vessel, run_surface, switches_on
export switch_shear, static_switch_length, wall_value, max_flux_slope
export FibrinModel, fibrin_rate, gel_time, ClotChannel, clot_channel, ClotState, gap, face_gap, min_gap, is_gel
export flow_rate, update_flow!, transport_field!, grow_gel!, run_clot, conversion, gel_reach, alternative_switch
export svg_lines, svg_field, clot_snapshot, svg_clot, clot_movie
export OxygenTissue, MicroVessel, TissueSlice, krogh_coefficient, consumption, with_open, xcenters, ycenters
export vessel_cells, oxygen_field, tissue_state, krogh_profile, krogh_supply_radius, radial_profile, hex_vessels
export coagulation_starts, apply_clot_rule
export CellModel, CellGrid, TissueCells, switch_below, cell_rates, cell_grid, oxygen_with_cells!, tissue_cells
export oxygen_use, settle_oxygen!, step_cells!, longest_step, cell_summary, advance!, fisher_speed
export rule_from_table, vessel_zones, hypoxic_share, tf_loop, tf_loop_cells
export VesselNetwork, nnodes, nsegments, with_diameters, network_flow, pressure_for_mean_shear, clot_cascade
export honeycomb_network, rule_with_width, network_layout, network_zones, network_grid, network_oxygen, network_loop
export chain_lattice_network, diamond_network, has_way_through, random_cut_share
export network_flow_cg, anoxic_share_3d
export distance_map, distance_rule, beyond_reach, calibrate_reach, coarse_field, calibrate_coarse, cord_profile, cord_rim
export oxygen_field_3d, segment_cells, calibrate_coarse_3d
export BloodO2, o2_saturation, o2_content, o2_pressure, oxygen_field_walls, blood_oxygen, flow_oxygen
export cell_snapshot, svg_cells, cells_movie
export fmt_fixed, fmt_sci, fmt_g, fmt_int
export sample_quantile, describe, bootstrap_ci, bootstrap_diff_ci, paired_comparison, wilson_ci, holm_adjust
export SBMLModel, SBMLReaction, read_sbml, compare_with_table
export womersley_number, womersley_impedance, bessel_j0j1, compliance_from_wave_speed, wall_compliance
export line_admittance, harmonic_flow

end
