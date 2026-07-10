from __future__ import annotations

from pathlib import Path
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from object import System


# ======================================================================
# Constants
# ======================================================================

VECTOR_KEYS = [
    "mean direction",
    "mean direction, predict",
    "mean direction, theory",
    # For the file 'execute_other_VQE.py'
    "parameters",
    "iterated_parameters"
]

VECTOR_FILENAME_MAP = {
    "mean direction": "mean_direction",
    "mean direction, predict": "mean_direction_predict",
    "mean direction, theory": "mean_direction_theory",
}

PART_RE = re.compile(r"part-(\d+)\.parquet$")


# ======================================================================
# Basic helpers
# ======================================================================

def _find_available_rep(metadata_dir: Path, rep: int) -> int:
    while (metadata_dir / f"part-{rep:03d}.parquet").exists():
        rep += 1
    return rep


def _rep_from_part_path(p: Path) -> int:
    m = PART_RE.search(p.name)
    if not m:
        raise ValueError(f"Unexpected part filename: {p.name}")
    return int(m.group(1))


def _scalar_parts(root: str | Path, parts_glob: str = "part-*.parquet") -> list[Path]:
    root = Path(root)
    parts = sorted((root / "scalars").glob(parts_glob))
    if not parts:
        raise FileNotFoundError(f"No parquet parts found in {(root / 'scalars')}")
    return parts


def _load_long_df(
        root: str | Path,
        keys: list[str],
        parts_glob: str = "part-*.parquet",
        iteration_col: str = "iteration",
) -> pd.DataFrame:
    dfs = []

    for p in _scalar_parts(root, parts_glob):
        df = pd.read_parquet(p)

        missing = [k for k in keys if k not in df.columns]
        if missing:
            raise KeyError(f"Missing columns {missing} in {p}")

        tmp = df[keys].copy()
        tmp["rep"] = _rep_from_part_path(p)
        tmp[iteration_col] = np.arange(len(tmp), dtype=int)
        dfs.append(tmp)

    return pd.concat(dfs, ignore_index=True)


def _ground_energy(hamiltonian_dict: dict, scaled: bool = False, final=False) -> float:
    system = System(hamiltonian_dict).generate()
    style = "scaled" if scaled else "normal"
    # totest
    if not final:
        return system.energy_gap(0, 0, style=style)
    return system.energy_gap(-1, -1, style=style)


def _required_columns_for_plot_key(key: str) -> list[str]:
    if key == "energy error":
        return ["energy"]
    if key == "num_measure, cumulative":
        return ["num_measure", "num_generate"]
    if key == "num_generate, cumulative":
        return ["num_generate"]
    return [key]


def _transform_from_df(
        df: pd.DataFrame,
        key: str,
        hamiltonian_dict: dict | None = None,
) -> np.ndarray:
    """
    Transform a DataFrame into the plotted y-array for the requested key.

    Supported derived keys:
        - 'energy error'
        - 'num_measure, cumulative'
    """
    if key == "energy error":
        if hamiltonian_dict is None:
            raise ValueError("hamiltonian_dict is required for 'energy error'")
        y = df["energy"].to_numpy(dtype=float)
        return y - _ground_energy(hamiltonian_dict, scaled=False)

    if key in ['num_measure, cumulative', 'num_generate, cumulative']:
        num_generate = df["num_generate"].to_numpy(dtype=float)
        if key == 'num_measure, cumulative':
            num_measure = df["num_measure"].to_numpy(dtype=float)
            total = num_measure * num_generate
            return np.cumsum(total)
        return np.cumsum(num_generate)

    return df[key].to_numpy(dtype=float)


def _key_changer(key):
    key_label_dict = {
        'a-value': r'$A_p(\kappa)$',
        'kappa': r'$\kappa$',
        'kappa, predict': r'$\kappa_{predict}$',
        'kappa, theory': r'$\kappa_{th}$',
        'prob_success': r'$p_{succ}$',
        'prob_accept': r'$p_a$',
        'num_accept': r'$N_a$',
        'num_generate': r'$N_g$',
        'num_measure': r'$m$',
        'num_actual_accept': r'$N_a\prime$',
        'energy': r'Energy (hartree)',
        'scaled energy': r'Energy (scaled)',
        'fidelity': r'Fidelity',

        'energy error': r'Error (hartree)',
        'num_measure, cumulative': r'Used samples',
        'num_generate, cumulative': r'Generated samples',
    }
    return key_label_dict[key]

def _finalize_plot(
        key: str,
        graph_option: list,
        save_path: str | Path | None,
        subdir: str,
):
    plt.xlabel("Iteration", fontsize=28, labelpad=15) #44: for paper figure
    plt.ylabel(_key_changer(key), fontsize=28, labelpad=15) #44: for paper figure
    plt.xlim(graph_option[0])
    plt.ylim(graph_option[1])
    plt.xticks(graph_option[2], fontsize=24) #40: for paper figure
    plt.yticks(graph_option[3], fontsize=24) #40: for paper figure
    plt.tick_params(length=18, direction='in', pad=10)
    #plt.grid()

    ax = plt.gca()
    ax.spines["top"].set_color(None)
    ax.spines["right"].set_color(None)
    plt.legend(fontsize=18) #32: for paper figure

    if save_path is not None:
        save_dir = Path(save_path) / subdir
        save_dir.mkdir(parents=True, exist_ok=True)
        plt.savefig(save_dir / f"{key}.png", bbox_inches="tight", transparent=True)

    plt.show()


# ======================================================================
# Save raw experiment outputs
# ======================================================================

def save_parameter_data(data: dict, output_dir: str | Path, rep: int) -> int:
    """
    Save scalar and vector data for one repetition.

    When called from parallel workers each worker supplies a unique `rep`,
    so _find_available_rep is bypassed to prevent race conditions where two
    workers could read the same 'next available' number before either has
    written its file.
    """
    root = Path(output_dir)
    scalars_dir = root / "scalars"
    vectors_dir = root / "vectors"

    scalars_dir.mkdir(parents=True, exist_ok=True)
    vectors_dir.mkdir(parents=True, exist_ok=True)

    # Only fall back to collision search when running sequentially (rep file
    # already exists), which preserves the original behaviour for non-parallel
    # usage while being safe under ProcessPoolExecutor where every rep is unique.
    part_path = scalars_dir / f"part-{rep:03d}.parquet"
    if part_path.exists():
        rep = _find_available_rep(scalars_dir, rep)

    vector_data = {k: data[k] for k in VECTOR_KEYS if k in data}
    scalar_data = {k: v for k, v in data.items() if k not in VECTOR_KEYS}

    df = pd.DataFrame(scalar_data)
    df.to_parquet(scalars_dir / f"part-{rep:03d}.parquet", index=False)

    for key, seq in vector_data.items():
        arr = np.asarray(seq)
        base = VECTOR_FILENAME_MAP.get(key, key.replace(" ", "_").replace(",", ""))
        np.save(vectors_dir / f"{base}_{rep:03d}.npy", arr)

    return rep


# ======================================================================
# Mean over repetitions by iteration
# ======================================================================

def mean_over_reps_by_iteration(
        root: str | Path,
        key: str,
        parts_glob: str = "part-*.parquet",
        iteration_col: str = "iteration",
) -> np.ndarray:
    df = _load_long_df(root, [key], parts_glob=parts_glob, iteration_col=iteration_col)
    mean_series = df.groupby(iteration_col, sort=True)[key].mean()
    return mean_series.to_numpy()


def mean_over_reps_by_iteration_multi(
        root: str | Path,
        keys: list[str],
        parts_glob: str = "part-*.parquet",
        iteration_col: str = "iteration",
) -> pd.DataFrame:
    df = _load_long_df(root, keys, parts_glob=parts_glob, iteration_col=iteration_col)
    return df.groupby(iteration_col, sort=True)[keys].mean().reset_index()


def save_averaged_data(output_dir: str | Path, keys: list[str]) -> None:
    out = Path(output_dir)
    mean_df = mean_over_reps_by_iteration_multi(out, keys=keys)
    mean_df.to_parquet(out / "mean_scalar.parquet", index=False)
    mean_df.to_csv(out / "mean_scalar.csv", index=False)


# ======================================================================
# Statistics by iteration
# ======================================================================

def load_scalars_long(
        root: str | Path,
        keys: list[str],
        parts_glob: str = "part-*.parquet",
        iteration_col: str = "iteration",
) -> pd.DataFrame:
    return _load_long_df(root, keys, parts_glob=parts_glob, iteration_col=iteration_col)


def mean_std_sem_ci_by_iteration(
        root: str | Path,
        keys: list[str],
        ci: float = 0.95,
        parts_glob: str = "part-*.parquet",
        iteration_col: str = "iteration",
) -> dict[str, pd.DataFrame]:
    if abs(ci - 0.95) > 1e-12:
        raise ValueError("Currently only ci=0.95 is supported.")

    z = 1.96
    df = _load_long_df(root, keys, parts_glob=parts_glob, iteration_col=iteration_col)
    g = df.groupby(iteration_col, sort=True)

    out: dict[str, pd.DataFrame] = {}
    for k in keys:
        n = g[k].count()
        mean = g[k].mean()
        std = g[k].std(ddof=1)
        sem = std / np.sqrt(n)
        ci_low = mean - z * sem
        ci_high = mean + z * sem

        out[k] = pd.DataFrame({
            iteration_col: mean.index.to_numpy(),
            "n": n.to_numpy(),
            "mean": mean.to_numpy(),
            "std": std.to_numpy(),
            "sem": sem.to_numpy(),
            "ci95_low": ci_low.to_numpy(),
            "ci95_high": ci_high.to_numpy(),
        })

    return out


def save_mean_std_sem_ci(
        output_dir: str | Path,
        keys: list[str],
        out_subdir: str = "averaged data",
        ci: float = 0.95,
) -> Path:
    output_dir = Path(output_dir)
    out_dir = output_dir / out_subdir
    out_dir.mkdir(parents=True, exist_ok=True)

    stats = mean_std_sem_ci_by_iteration(output_dir, keys=keys, ci=ci)

    for k, dfk in stats.items():
        safe = k.replace("/", "_").replace("\\", "_")
        dfk.to_parquet(out_dir / f"{safe}.parquet", index=False)
        dfk.to_csv(out_dir / f"{safe}.csv", index=False)

    return out_dir


# ======================================================================
# Plot y-key vs cumulative sample count
# ======================================================================

def plot_vs_cumulative_samples(
        root: str | Path,
        directories: dict,
        y_key: str,
        cumulative_key: str = "num_measure, cumulative",
        graph_option: list | None = None,
        draw_type: str = "average",
        error_type: str = "std",
        up_to: int | None = None,
        show_mean: bool = True,
        alpha: float = 0.3,
        hamiltonian_dict: dict | None = None,
        save_path: str | Path | None = None,
):
    """
    Plot y_key (e.g. 'fidelity', 'energy error') on the y-axis against
    cumulative sample count on the x-axis.

    The x-coordinate of iteration i is:
        x[0] = 0  (initial value, before any samples are drawn)
        x[i] = sum of cumulative_key values from iteration 1 to i

    Parameters
    ----------
    root : str | Path
        Base data directory that contains sub-directories listed in `directories`.
    directories : dict
        {sub_directory_name: legend_label}  — same format as other plot functions.
    y_key : str
        Scalar key to plot on the y-axis. Supports 'energy error' as a derived key.
    cumulative_key : str
        Key whose cumulative sum forms the x-axis.
        'num_measure, cumulative' : uses num_measure * num_generate  (default)
        'num_generate, cumulative': uses num_generate only
    graph_option : list | None
        [x_lim, y_lim, x_ticks, y_ticks].  None disables axis overrides.
    draw_type : str
        'individual' — one curve per rep (+ optional mean line)
        'average'    — mean curve with error band across reps
    error_type : str
        'std' | 'sem' | 'ci95'  (used only when draw_type == 'average')
    up_to : int | None
        Limit the number of reps shown (individual mode only).
    show_mean : bool
        Overlay a thick mean curve in individual mode.
    alpha : float
        Transparency of individual rep curves.
    hamiltonian_dict : dict | None
        Required when y_key == 'energy error'.
    save_path : str | Path | None
        If given, the figure is saved under save_path/vs_cumulative_samples/.
    """
    # ------------------------------------------------------------------ #
    # Validation
    # ------------------------------------------------------------------ #
    supported_y = {'fidelity', 'energy', 'energy error', 'scaled energy'}
    if y_key not in supported_y:
        raise ValueError(f"y_key must be one of {supported_y}, got '{y_key}'.")

    supported_cum = {'num_measure, cumulative', 'num_generate, cumulative'}
    if cumulative_key not in supported_cum:
        raise ValueError(f"cumulative_key must be one of {supported_cum}.")

    if y_key == 'energy error' and hamiltonian_dict is None:
        raise ValueError("hamiltonian_dict is required when y_key == 'energy error'.")

    if draw_type not in ('individual', 'average'):
        raise ValueError("draw_type must be 'individual' or 'average'.")

    if error_type not in ('std', 'sem', 'ci95'):
        raise ValueError("error_type must be 'std', 'sem', or 'ci95'.")

    # ------------------------------------------------------------------ #
    # Helpers
    # ------------------------------------------------------------------ #
    def _cum_x(df: pd.DataFrame) -> np.ndarray:
        """
        Build x-coordinates: [0, c1, c1+c2, c1+c2+c3, ...]
        The initial value (row 0) sits at x=0; each subsequent row is placed
        at the cumulative total *up to and including* that iteration.
        """
        num_gen = df["num_generate"].to_numpy(dtype=float)
        if cumulative_key == "num_measure, cumulative":
            num_meas = df["num_measure"].to_numpy(dtype=float)
            increments = num_meas * num_gen
        else:
            increments = num_gen

        # Row 0 → x = 0 (initial state, no samples consumed yet)
        # Row i → x = sum(increments[0:i])  i.e. cumsum shifted by one
        cumulative = np.concatenate([[0.0], np.cumsum(increments[:-1])])
        return cumulative

    def _y_values(df: pd.DataFrame) -> np.ndarray:
        if y_key == 'energy error':
            ground = _ground_energy(hamiltonian_dict, scaled=False)
            return df["energy"].to_numpy(dtype=float) - ground
        return df[y_key].to_numpy(dtype=float)

    required_y_col = "energy" if y_key == "energy error" else y_key
    required_cols = [required_y_col, "num_generate"] + (
        ["num_measure"] if cumulative_key == "num_measure, cumulative" else []
    )

    colors = ["blue", "red", "green", "orange", "purple",
              "aqua", "salmon", "lime", "goldenrod", "deeppink"]

    fig, ax = plt.subplots(figsize=(16, 9))
    ax.xaxis.get_offset_text().set_fontsize(20)

    # ------------------------------------------------------------------ #
    # Individual mode
    # ------------------------------------------------------------------ #
    if draw_type == 'individual':
        x_final_values = []
        for dir_idx, directory in enumerate(list(directories.keys())):
            label   = directories[directory]
            color   = colors[dir_idx % len(colors)]
            exp_root = Path(f"{root}{directory}")
            parts   = _scalar_parts(exp_root)

            if up_to is not None:
                parts = parts[:up_to]

            x_curves, y_curves = [], []
            for p in parts:
                df = pd.read_parquet(p)
                missing = [c for c in required_cols if c not in df.columns]
                if missing:
                    raise KeyError(f"Missing columns {missing} in {p}")

                x_curves.append(_cum_x(df))
                y_curves.append(_y_values(df))
                x_final_values.append(_cum_x(df)[-1])
            for x, y in zip(x_curves, y_curves):
                ax.plot(x, y, alpha=alpha, color=color)

            if show_mean:
                min_len = min(len(y) for y in y_curves)
                # Interpolate all reps onto the x-grid of the first rep
                x_ref = x_curves[0][:min_len]
                y_interp = np.vstack([
                    np.interp(x_ref, xc[:min_len], yc[:min_len])
                    for xc, yc in zip(x_curves, y_curves)
                ])
                ax.plot(x_ref, y_interp.mean(axis=0),
                         linewidth=4, color=color, label=label)

    # ------------------------------------------------------------------ #
    # Average mode
    # ------------------------------------------------------------------ #
    else:
        x_final_values = []
        for dir_idx, directory in enumerate(list(directories.keys())):
            label    = directories[directory]
            color    = colors[dir_idx % len(colors)]
            exp_root = Path(f"{root}{directory}")
            parts    = _scalar_parts(exp_root)
            if up_to is not None:
                parts = parts[:up_to]

            # Load all reps
            all_x, all_y = [], []
            for p in parts:
                df = pd.read_parquet(p)
                missing = [c for c in required_cols if c not in df.columns]
                if missing:
                    raise KeyError(f"Missing columns {missing} in {p}")
                all_x.append(_cum_x(df))
                all_y.append(_y_values(df))

            # Use the shortest rep as the common x-grid
            min_len = min(len(x) for x in all_x)
            x_ref   = all_x[0][:min_len]

            # Interpolate every rep onto x_ref
            y_mat = np.vstack([
                np.interp(x_ref, xc[:min_len], yc[:min_len])
                for xc, yc in zip(all_x, all_y)
            ])   # shape: (n_reps, min_len)

            mean_y = y_mat.mean(axis=0)
            std_y  = y_mat.std(axis=0, ddof=1)
            sem_y  = std_y / np.sqrt(len(all_x))
            z      = 1.96
            ci_low  = mean_y - z * sem_y
            ci_high = mean_y + z * sem_y
            x_final_values.append(x_ref[-1])
            ax.plot(x_ref, mean_y, linewidth=4, color=color, label=label, zorder=2)

            if error_type == 'std':
                plt.fill_between(x_ref, mean_y - std_y, mean_y + std_y,
                                 color=color, alpha=0.2, zorder=1, edgecolor=None)
            elif error_type == 'sem':
                plt.fill_between(x_ref, mean_y - sem_y, mean_y + sem_y,
                                 color=color, alpha=0.2, zorder=1, edgecolor=None)
            elif error_type == 'ci95':
                plt.fill_between(x_ref, ci_low, ci_high,
                                 color=color, alpha=0.2, zorder=1, edgecolor=None)

    # ------------------------------------------------------------------ #
    # Reference lines
    # ------------------------------------------------------------------ #
    if y_key == "fidelity":
        x_max = plt.gca().get_xlim()[1]
        ax.plot([0, x_max], [0.999, 0.999],
                 lw=4, c='k', ls='--', zorder=0)

    if y_key in ('energy', 'scaled energy') and hamiltonian_dict is not None:
        ground = _ground_energy(hamiltonian_dict, scaled=(y_key == 'scaled energy'))
        plt.axhline(ground, color='k', linewidth=4, label='ground energy')

    if y_key == 'energy error':
        x_max = plt.gca().get_xlim()[1]
        ax.plot([0, x_max], [0.0016, 0.0016], lw=4, c='k', ls='--', zorder=0)
        plt.yscale('log')
        #plt.fill_between([0, x_max], 0, 0.0016,
        #                 alpha=0.1, color='black', edgecolor=None)

    # ------------------------------------------------------------------ #
    # Axes & labels
    # ------------------------------------------------------------------ #
    plt.xlabel(_key_changer(cumulative_key), fontsize=28) #44: for paper figure
    plt.ylabel(_key_changer(y_key), fontsize=28) #44: for paper figure

    if graph_option is not None:
        x_lim = graph_option[0] if graph_option[0] is not None else (0, min(x_final_values))
        plt.xlim(x_lim)
        plt.ylim(graph_option[1])
        plt.xticks(graph_option[2], fontsize=24) #40: for paper figure
        plt.yticks(graph_option[3], fontsize=24) #40: for paper figure
    else:
        plt.xticks(fontsize=24) #40: for paper figure
        plt.yticks(fontsize=24) #40: for paper figure

    #plt.grid()
    plt.tick_params(length=10, direction='in', pad=10)
    ax = plt.gca()
    ax.spines["top"].set_color(None)
    ax.spines["right"].set_color(None)
    plt.legend(fontsize=18) #32: for paper figure

    if save_path is not None:
        save_dir = Path(save_path) / "vs_cumulative_samples"
        save_dir.mkdir(parents=True, exist_ok=True)
        plt.savefig(save_dir / f"{y_key.replace(' ', '_')}_vs_{cumulative_key.replace(', ', '_')}.png",
                    bbox_inches="tight", transparent=True)

    plt.show()


# ======================================================================
# Plot raw repetition curves
# ======================================================================

def plot_key_over_reps(
        root: str | Path,
        directories: dict,
        key: str,
        graph_option: list,
        up_to: int | None = None,
        parts_glob: str = "part-*.parquet",
        show_mean: bool = True,
        alpha: float = 0.3,
        hamiltonian_dict: dict | None = None,
        save_path: str | Path | None = None,
        extra: bool = False,
):
    colors = ["blue", "red", "green", "orange", "purple",
              "aqua", "salmon", "lime", "goldenrod", "deeppink"]

    fig, ax = plt.subplots(figsize=(16, 9))
    ax.xaxis.get_offset_text().set_fontsize(20)
    ax.yaxis.get_offset_text().set_fontsize(20)

    for dir_idx, directory in enumerate(list(directories.keys())):
        dictionary_copy = hamiltonian_dict.copy()
        if type(hamiltonian_dict['name']) == list:
            name = hamiltonian_dict['name'][dir_idx]
            reduce = hamiltonian_dict['reduce'][dir_idx]
            dictionary_copy['name'] = name
            dictionary_copy['reduce'] = reduce

        label = directories[directory]
        exp_root = Path(f"{root}{directory}")
        parts = _scalar_parts(exp_root, parts_glob)

        if up_to is not None:
            if up_to <= 0:
                raise ValueError("up_to must be a positive integer or None.")
            parts = parts[:up_to]

        required_cols = _required_columns_for_plot_key(key)
        curves = []

        for p in parts:
            df = pd.read_parquet(p)

            missing = [col for col in required_cols if col not in df.columns]
            if missing:
                raise KeyError(f"Missing columns {missing} in {p}")

            y = _transform_from_df(
                df,
                key=key,
                hamiltonian_dict=dictionary_copy,
            )
            # Data adjust
            if key in ["num_actual_accept", "overlap"]:
                y = y[1:]
            curves.append(y)

        color = colors[dir_idx % len(colors)]

        if key in ["energy", "scaled energy"] and dictionary_copy is not None:
            ground = _ground_energy(
                dictionary_copy,
                scaled=(key == "scaled energy"),
            )
            final = _ground_energy(
                dictionary_copy,
                scaled=(key == "scaled energy"),
                final=True
            )
            x_ground = np.arange(len(curves[0]))
            plt.plot(
                x_ground,
                np.full(len(curves[0]), ground),
                color="k",
                linewidth=4,
                label="ground energy" if dir_idx == 0 else None,
            )
            plt.plot(
                x_ground,
                np.full(len(curves[0]), final),
                color="k",
                linewidth=4,
                label="largest energy" if dir_idx == 0 else None,
            )

        if key == "fidelity":
            plt.plot(np.arange(len(curves[0])), np.ones(len(curves[0])) * 0.999,
                     lw=4, c='k', ls='--', zorder=0)

        if key == "energy error":
            plt.plot(np.arange(len(curves[0])), np.ones(len(curves[0])) * 0.0016,
                     lw=4, c='k', ls='--', zorder=0)
            plt.yscale('log')

            #plt.fill_between(
            #    np.arange(len(curves[0])), np.zeros(len(curves[0])), np.ones(len(curves[0])) * 0.0016,
            #    alpha=0.1, color='black', edgecolor=None
            #)

        for y in curves:
            x = np.arange(len(y))
            plt.plot(x, y, alpha=alpha, color=color)

        if show_mean:
            min_len = min(len(y) for y in curves)
            stacked = np.vstack([y[:min_len] for y in curves])
            mean_y = stacked.mean(axis=0)
            x = np.arange(min_len)
            plt.plot(
                x,
                mean_y,
                linewidth=4,
                color=color,
                label=label,
            )

    _finalize_plot(key, graph_option, save_path, "individual")


# ======================================================================
# Plot averaged curves with error bands
# ======================================================================

def plot_key_with_errorbar(
        path: str | Path,
        directories: dict,
        key: str,
        graph_option: list,
        error_type: str = "std",
        hamiltonian_dict: dict | None = None,
        save_path: str | Path | None = None,
        extra: list | None = None,
):
    colors = ["blue", "red", "green", "orange", "purple",
              "aqua", "tomato", "lawngreen", "goldenrod", "violet"]

    fig, ax = plt.subplots(figsize=(16, 9))
    ax.xaxis.get_offset_text().set_fontsize(20)
    ax.yaxis.get_offset_text().set_fontsize(20)

    for dir_idx, directory in enumerate(list(directories.keys())):
        dictionary_copy = hamiltonian_dict.copy()
        if type(hamiltonian_dict['name']) == list:
            name = hamiltonian_dict['name'][dir_idx]
            reduce = hamiltonian_dict['reduce'][dir_idx]
            dictionary_copy['name'] = name
            dictionary_copy['reduce'] = reduce

        label = directories[directory]
        if extra is not None:
            dictionary_copy['distance'] = extra[dir_idx]

        if key == "energy error":
            stats_path = Path(f"{path}{directory}/averaged data/energy.parquet")
        elif key in ["num_measure, cumulative", "num_generate, cumulative"]:
            meas_path = Path(f"{path}{directory}/averaged data/num_measure.parquet")
            gen_path = Path(f"{path}{directory}/averaged data/num_generate.parquet")
            if not meas_path.exists():
                raise FileNotFoundError(f"Stats file not found: {meas_path}")
            if not gen_path.exists():
                raise FileNotFoundError(f"Stats file not found: {gen_path}")
        else:
            stats_path = Path(f"{path}{directory}/averaged data/{key}.parquet")
            if not stats_path.exists():
                raise FileNotFoundError(f"Stats file not found: {stats_path}")

        color = colors[dir_idx % len(colors)]

        if key in ["num_measure, cumulative", "num_generate, cumulative"]:
            df_meas = pd.read_parquet(meas_path)
            df_gen = pd.read_parquet(gen_path)

            x = df_meas["iteration"].to_numpy()
            if key == "num_measure, cumulative":
                mean_total = df_meas["mean"].to_numpy(dtype=float) * df_gen["mean"].to_numpy(dtype=float)
                y = np.cumsum(mean_total)
            elif key == "num_generate, cumulative":
                mean_total = df_gen["mean"].to_numpy(dtype=float)
                y = np.cumsum(mean_total)
            plt.plot(
                x,
                y,
                linewidth=4,
                color=color,
                label=label,
                zorder=2,
            )

            if error_type == "std":
                err_ratio = df_meas["std"].to_numpy(dtype=float) / df_gen["mean"].to_numpy(dtype=float)
                err = np.cumsum(err_ratio)
                plt.fill_between(
                    x,
                    y - err,
                    y + err,
                    color=color,
                    alpha=0.2,
                    zorder=1,
                    edgecolor=None
                    )

            elif error_type == "sem":
                err_ratio = df_meas["sem"].to_numpy(dtype=float) / df_gen["mean"].to_numpy(dtype=float)
                err = np.cumsum(err_ratio)
                plt.fill_between(
                    x,
                    y - err,
                    y + err,
                    color=color,
                    alpha=0.2,
                    label=f"{label}_sem",
                    zorder=1,
                    edgecolor=None
                    )

            elif error_type == "ci95":
                low_ratio = df_meas["ci95_low"].to_numpy(dtype=float) / df_gen["mean"].to_numpy(dtype=float)
                high_ratio = df_meas["ci95_high"].to_numpy(dtype=float) / df_gen["mean"].to_numpy(dtype=float)
                low = np.cumsum(low_ratio)
                high = np.cumsum(high_ratio)
                plt.fill_between(
                    x,
                    low,
                    high,
                    color=color,
                    alpha=0.2,
                    label=f"{label}_95%CI",
                    zorder=1,
                    edgecolor=None
                )

            else:
                raise ValueError("error_type must be one of: 'std', 'sem', 'ci95'")

            continue

        df = pd.read_parquet(stats_path)

        x = df["iteration"].to_numpy()
        y = _transform_from_df(
            pd.DataFrame({"energy": df["mean"]}) if key == "energy error"
            else pd.DataFrame({key: df["mean"]}),
            key=key,
            hamiltonian_dict=dictionary_copy,
        )
        # Data adjust
        if key in ["num_actual_accept", "overlap"]:
            x = x[:-1]
            y = y[1:]

        if key in ["energy", "scaled energy"] and dictionary_copy is not None:
            ground = _ground_energy(
                dictionary_copy,
                scaled=(key == "scaled energy"),
            )
            plt.plot(
                x,
                np.full(len(x), ground),
                color="k",
                linewidth=4,
                label="ground energy" if dir_idx == 0 else None,
            )

        if key == "fidelity":
            plt.plot(np.arange(len(x)), np.ones(len(x)) * 0.999,
                     lw=4, c='k', ls='--', zorder=0)

        if key == "energy error":
            plt.plot(np.arange(len(x)), np.ones(len(x)) * 0.0016,
                     lw=4, c='k', ls='--', zorder=0)
            plt.yscale('log')
            #plt.fill_between(
            #    np.arange(len(x)), np.zeros(len(x)), np.ones(len(x)) * 0.0016,
            #    alpha=0.1, color='black', edgecolor=None
            #)

        # totest
        if key == 'energy':
            print(y[-1])
        plt.plot(
            x,
            y,
            linewidth=4,
            color=color,
            label=label,
            zorder=2,
        )

        if error_type == "std":
            err = df["std"].to_numpy(dtype=float)
            # totest
            #if key == 'energy':
            #    print(f'{err[-1]}')
            if key in ["num_actual_accept", "overlap"]:
                err = err[1:]
            plt.fill_between(
                x,
                y - err,
                y + err,
                color=color,
                alpha=0.2,
                zorder=1,
                edgecolor=None
                )

        elif error_type == "sem":
            err = df["sem"].to_numpy(dtype=float)
            plt.fill_between(
                x,
                y - err,
                y + err,
                color=color,
                alpha=0.2,
                label=f"{label}_sem",
                zorder=1,
                edgecolor=None
                )

        elif error_type == "ci95":
            if key == "energy error":
                low = df["ci95_low"].to_numpy(dtype=float) - _ground_energy(dictionary_copy, scaled=False)
                high = df["ci95_high"].to_numpy(dtype=float) - _ground_energy(dictionary_copy, scaled=False)
            else:
                low = df["ci95_low"].to_numpy(dtype=float)
                high = df["ci95_high"].to_numpy(dtype=float)

            plt.fill_between(
                x,
                low,
                high,
                color=color,
                alpha=0.2,
                label=f"{label}_95%CI",
                zorder=1,
            )

        else:
            raise ValueError("error_type must be one of: 'std', 'sem', 'ci95'")

    _finalize_plot(key, graph_option, save_path, "average")
