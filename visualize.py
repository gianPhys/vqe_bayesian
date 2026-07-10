from datafile import plot_key_over_reps, plot_key_with_errorbar, plot_vs_cumulative_samples


# ======================================================================
# Basic settings
# ======================================================================

n_rep = 10
address = '/home/kwangil/data/'
theme = '260427_test'

draw_type = 'average'    # 'individual' or 'average'
error_type = 'std'          # 'std', 'sem', 'ci95' (used only when draw_type == 'average')

directories = {
    'heh+_random_12initialK_num_0.005inf': r'Our algorithm',
    #'test2_nelder_mead_uccsd': r'UCCSD',
}

# Used for ground-energy reference lines in:
#   'energy', 'scaled energy', 'energy error'
hamiltonian_dict = {
    'name': 'heh+', #['heh+', 'beh2', 'h2'],
    'strings': ['i', 'x', 'y'],
    'coefficients': [1, 2, 3],
    'reduce': True, #[True, True, False],
    #'distance': [0.135, 0.435, 0.735, 1.035, 1.335, 1.635, 1.935, 2.235, 2.535, 2.835],
    'interleave': False,
}

# ======================================================================
# Figure options
# Each entry: [x_lim, y_lim, x_ticks, y_ticks]
# ======================================================================

x_lim = (0, None)
figure_dict = {
    'energy': [x_lim, None, None, None],
    'fidelity': [x_lim, (0.99, 1), None, [0.99, 0.999, 1]],
}

extra_figure_dict = {
    'energy error': [x_lim, None, None, [1e-6, 1e-3, 1]],
    'num_measure, cumulative': [x_lim, (0, None), None, None],
    'num_generate, cumulative': [x_lim, (0, None), None, None],
}


# ======================================================================
# Save location
# ======================================================================

save_root = f'{address}{theme}/'

# ======================================================================
# Plotting
# ======================================================================

if draw_type == 'individual':
    for key, graph_option in figure_dict.items():
        plot_key_over_reps(
            root=address,
            directories=directories,
            key=key,
            graph_option=graph_option,
            up_to=n_rep,
            show_mean=True,
            alpha=0.2,
            hamiltonian_dict=hamiltonian_dict,
            save_path=save_root,
        )

    for key, graph_option in extra_figure_dict.items():
        plot_key_over_reps(
            root=address,
            directories=directories,
            key=key,
            graph_option=graph_option,
            up_to=n_rep,
            show_mean=True,
            alpha=0.2,
            hamiltonian_dict=hamiltonian_dict,
            save_path=save_root,
            extra=True,
        )

elif draw_type == 'average':
    for key, graph_option in figure_dict.items():
        plot_key_with_errorbar(
            path=address,
            directories=directories,
            key=key,
            graph_option=graph_option,
            error_type=error_type,
            hamiltonian_dict=hamiltonian_dict,
            save_path=save_root,
        )

    for key, graph_option in extra_figure_dict.items():
        plot_key_with_errorbar(
            path=address,
            directories=directories,
            key=key,
            graph_option=graph_option,
            error_type=error_type,
            hamiltonian_dict=hamiltonian_dict,
            save_path=save_root,
            extra=None,
        )

else:
    raise ValueError("draw_type must be either 'individual' or 'average'")


# ======================================================================
# Plot y-key vs cumulative sample count
# ======================================================================

vs_cumulative_figure_dict = {
    'fidelity':     [None, (0.99, 1), None, [0.99, 0.999, 1]],
    'energy error': [None, None, None, None],
}

for key, graph_option in vs_cumulative_figure_dict.items():
    plot_vs_cumulative_samples(
        root=address,
        directories=directories,
        up_to=n_rep,
        y_key=key,
        cumulative_key='num_measure, cumulative',   # 'num_generate, cumulative'로 변경 가능
        graph_option=graph_option,
        draw_type=draw_type,          # 위에서 설정한 draw_type 재사용
        error_type=error_type,        # 위에서 설정한 error_type 재사용
        show_mean=True,
        alpha=0.2,
        hamiltonian_dict=hamiltonian_dict,
        save_path=save_root,
    )