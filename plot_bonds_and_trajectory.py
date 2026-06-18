# Written by: AJ Vetturini, Bex Taylor's Lab, Carnegie Melon University

import plotly.graph_objs as go
from plotly.subplots import make_subplots

import argparse


def read_trajectory(dat_path):
    """ Reads the trajectory file and returns the coordinates per time step for animations later """
    trajectory = {}
    
    with open(dat_path, 'r') as f:
        while True:
            t_line = f.readline()
            if not t_line: break # End of file reached
                
            b_line = f.readline()  # bounding box, ignore
            e_line = f.readline()  # energies, ignore
            
            current_frame_coords = []
            pos = f.tell()
            line = f.readline()
            while line and not line.strip().startswith('t ='):
                # Just store CGs, do not need a1 / a3 vectors for this viz
                line_data = [float(x) for x in line.split()]
                current_frame_coords.append([line_data[0], line_data[1], line_data[2]])
                pos = f.tell()
                line = f.readline()

            f.seek(pos) # Rewind so the next outer loop can read the 't =' line
            trajectory[int(t_line.split('=')[1].strip())] = current_frame_coords

    return trajectory

def read_sim_bond_results(sim_bonds_path):
    """ Reads the resultant H bonds observables file and passes back a dictionary per time step """
    steps_data = {}
    current_step = None

    with open(sim_bonds_path, 'r') as file:
        for line in file:
            line = line.strip()
            
            if not line: continue
            
            if "# step" in line:
                parts = line.split('#')
                current_step = int(parts[0].strip())
                steps_data[current_step] = []
            else:
                # parse the coordinate pairs per tiem step
                if current_step is not None:
                    try:
                        x, y = map(int, line.split())
                        steps_data[current_step].append((x, y))
                    except ValueError:
                        continue
                  
    return steps_data


def animate(trajectory_results, hbond_results, VIZ_BUFFER=10.0):
    """ 
    Uses plotly to show a plot of the H bond counts over trajectory on the left 
    and the animation of trajectory using color coding for H bond occupancy on the right 
    """
    fig = make_subplots(
        rows=1, cols=2, 
        specs=[[{"type": "xy"}, {"type": "scene"}]],
        subplot_titles=("H-Bond Count", "Trajectory of bonded (blue) versus unbonded (red) nucleotides")
    )

    steps = sorted(list(hbond_results.keys()))

    # Preprocess for global setting of axes
    all_x, all_y, all_z = [], [], []
    for step in steps:
        if step in trajectory_results:
            coords = trajectory_results[step]
            x, y, z = zip(*coords)
            all_x.extend(x)
            all_y.extend(y)
            all_z.extend(z)

    x_range = [min(all_x) - VIZ_BUFFER, max(all_x) + VIZ_BUFFER]
    y_range = [min(all_y) - VIZ_BUFFER, max(all_y) + VIZ_BUFFER]
    z_range = [min(all_z) - VIZ_BUFFER, max(all_z) + VIZ_BUFFER]

    # Static H-Bond Count on left 
    count_h_bonds = [len(hbond_results[k]) for k in steps]
    fig.add_trace(
        go.Scatter(x=steps, y=count_h_bonds, mode='lines', line=dict(width=3, color='black')),
        row=1, col=1
    )
    
    fig.update_xaxes(title_text="Simulation Step", title_font=dict(family="Arial", color="black"), row=1, col=1)
    fig.update_yaxes(title_text="H Bond Count", title_font=dict(family="Arial", color="black"), row=1, col=1)

    # Unpack the list of [x, y, z] sublists into separate x, y, and z tuples for the initial state
    initial_step = steps[0]
    initial_coords = trajectory_results.get(initial_step, trajectory_results.get(0, []))
    x_init, y_init, z_init = zip(*initial_coords)

    initial_bonded = hbond_results.get(initial_step, [])
    initial_bonded_ids = set([nt_id for paired_nt in initial_bonded for nt_id in paired_nt]) 
    initial_colors = ['blue' if i in initial_bonded_ids else 'red' for i in range(len(initial_coords))]

    fig.add_trace(
        go.Scatter3d(
            x=x_init, y=y_init, z=z_init, 
            mode='markers', 
            marker=dict(size=4, color=initial_colors, opacity=0.8)
        ),
        row=1, col=2
    )

    # Animate
    frames = []
    slider_steps = []

    for step in steps:
        if step not in trajectory_results: 
            continue
        
        bonded_elements = hbond_results[step]
        coords = trajectory_results[step]
        x, y, z = zip(*coords)

        bonded_ids = [nt_id for paired_nt in bonded_elements for nt_id in paired_nt]

        # Plot with coloring based on bonded_id (if id is in bonded, set blue color. Otherwise, red)
        frame_colors = ['blue' if i in bonded_ids else 'red' for i in range(len(coords))]
        frames.append(go.Frame(
            data=[go.Scatter3d(x=x, y=y, z=z, marker=dict(color=frame_colors))], 
            name=str(step),
            traces=[1]
        ))

        slider_steps.append(dict(
            method="animate",
            args=[[str(step)], dict(mode="immediate", frame=dict(duration=0, redraw=True), transition=dict(duration=0))],
            label=str(step)
        ))
        
    fig.frames = frames

    fig.update_layout(
        updatemenus=[dict(
            type="buttons",
            showactive=False,
            y=-0.15, 
            x=0.05,
            buttons=[
                dict(
                    label="Play",
                    method="animate",
                    args=[None, dict(frame=dict(duration=500, redraw=True), fromcurrent=True, transition=dict(duration=0))]
                ),
                dict(
                    label="Pause",
                    method="animate",
                    args=[[None], dict(frame=dict(duration=0, redraw=False), mode="immediate", transition=dict(duration=0))]
                )
            ]
        )],
        sliders=[dict(
            active=0,
            y=-0.15,
            x=0.2,
            len=0.8,
            steps=slider_steps,
            currentvalue=dict(prefix="Step: ", font=dict(size=14)),
            transition=dict(duration=0)
        )],
        showlegend=False,
        scene=dict(
            xaxis=dict(title='X', range=x_range),
            yaxis=dict(title='Y', range=y_range),
            zaxis=dict(title='Z', range=z_range),
            aspectmode='cube' 
        ),
        margin=dict(b=100)
    )

    fig.show()


if __name__ == '__main__':
    # Input for plotting are: 
    #   1) the simulation h bond results
    #   2) the input simulation dat (or conf) file
    #   3) the trajectory file
    # Example to run:
    # python .\plot_bonds_and_trajectory.py --dat knot.dat --traj sim_trajectory.dat --hbonds megan_sim_bonds.dat
    parser = argparse.ArgumentParser(description='Parse oxDNA simulation output files for plotting.')
    parser.add_argument('--dat', required=True, help='Path to the initial configuration dat file (e.g., knot.dat, kit_RBD.dat)')
    parser.add_argument('--traj', required=True, help='Path to the trajectory dat file (e.g., megan_sim_trajectory.dat)')
    parser.add_argument('--hbonds', required=True, help='Path to the simulation h-bond results (e.g., megan_sim_bonds_aj.dat)')

    
    args = parser.parse_args()

    hbond_results = read_sim_bond_results(args.hbonds)
    dat = read_trajectory(args.dat)
    trajectory_results = read_trajectory(args.traj)
    
    # Append dat to 0 step of trajecotry
    trajectory_results[0] = dat[0]

    # Plot counts on left and animation on the right of a subplots
    animate(trajectory_results, hbond_results)
