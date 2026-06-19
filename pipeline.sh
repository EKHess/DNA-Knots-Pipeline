#!/bin/bash

echo "Starting pipeline..."
echo ""
echo "Begin Stage 1 relaxation on CPU"
echo ""

/home/erichess/Documents/UCalgary/mythos/oxDNA/build/bin/oxDNA stage1_relax_input

echo ""
echo "Stage 1 relaxation COMPLETE."

echo ""
echo "Begin Stage 2 relaxation on GPU"
echo ""

/home/erichess/Documents/UCalgary/mythos/oxDNA/build/bin/oxDNA stage2_relax_input

echo ""
echo "Stage 2 Relaxation Complete"

echo ""
echo "Beginning Megan's MD Simulation on GPU"
echo ""

# Generate order parameters file for Megan's MD sim
python beta_write_op.py

# Run Megan's MD sim
/home/erichess/Documents/UCalgary/mythos/oxDNA/build/bin/oxDNA megan_sim_onGPU_input

# Plot results (h bonds vs. timestep)
python plot_bonds.py

echo ""
echo "Megan's MD simulation COMPLETE"
echo ""

echo "Analyzing bonds..."
echo ""

# Use generate_forces to create designed_pairs.txt (lists where all the H bonded pairs are)
oat generate_forces megan_sim_onGPU_input last_conf.dat -f designed_pairs.txt

# Use bond_analysis to create the JSON output file that can be used to visualize occupancy in oxView
oat bond_analysis megan_sim_onGPU_input megan_sim_trajectory.dat designed_pairs.txt -o hbond_results.json

# Copy files to a subdirectory for easy sharing later
mkdir share

cp bonds.png hbond_results.json kit_RBD.dat kit_RBD.top last_conf.dat megan_sim_bonds.dat megan_sim_h_bonds.png ./share

echo ""
echo "Bond Analysis COMPLETE"

echo ""
echo "Pipeline finished"
