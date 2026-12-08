import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os
from matplotlib.lines import Line2D
import json
import project_configuration as cfg
import utils.emit as emit
from utils.utils_general import PathUtils
import matplotlib.colors as mcolors
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
try:
    from scipy.interpolate import PchipInterpolator as _Pchip
except ImportError:
    _Pchip = None
import matplotlib.cm as cm
from gates import load_data
from utils.utils_statistical import DescriptorDiagnostics


def _build_color_map(substituents, colors, gradient_descriptor, gradient_values):

    if gradient_descriptor and gradient_values is not None:
        spec = cfg.SUBSTITUENT_FEATURES.get(gradient_descriptor, {})
        val_spec = spec.get("values", {})
        high_color = val_spec.get("high", "#FFD900")
        low_color = val_spec.get("low", "#2E1717")
        unknown = val_spec.get("unknown", "#888888")

        vals = [gradient_values.get(s, float("nan")) for s in substituents]
        finite = [v for v in vals if np.isfinite(v)]
        if not finite:
            return {s: unknown for s in substituents}

        vmin, vmax = min(finite), max(finite)
        rng = (vmax - vmin) if vmax > vmin else 1.0
        cmap = mcolors.LinearSegmentedColormap.from_list(
            "grad", [low_color, high_color]
        )
        return {
            s: (cmap((v - vmin) / rng) if np.isfinite(v) else unknown)
            for s, v in zip(substituents, vals)
        }

    if colors is None:
        cm = plt.get_cmap("tab10")
        return {s: cm(i % 10) for i, s in enumerate(substituents)}
    return dict(zip(substituents, colors))


def save_gradient_legend(
    substituents,
    gradient_descriptor,
    gradient_values,
    out_path,
    fg_color="black",
    figsize=(6, 1.2),
    dpi=300,
):

    if not gradient_descriptor or gradient_values is None:
        return None

    spec = cfg.SUBSTITUENT_FEATURES.get(gradient_descriptor, {})
    val_spec = spec.get("values", {})
    high_color = val_spec.get("high", "#FFD900")
    low_color = val_spec.get("low", "#2E1717")

    valid_items = [
        (s, gradient_values[s])
        for s in substituents
        if s in gradient_values and np.isfinite(gradient_values[s])
    ]
    if not valid_items:
        return None

    vals = [v for _, v in valid_items]
    vmin, vmax = min(vals), max(vals)

    cmap = mcolors.LinearSegmentedColormap.from_list("grad", [low_color, high_color])
    norm = mcolors.Normalize(vmin=vmin, vmax=vmax)

    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
    fig.subplots_adjust(bottom=0.55, top=0.85, left=0.08, right=0.92)

    cb = plt.colorbar(
        cm.ScalarMappable(norm=norm, cmap=cmap),
        cax=ax,
        orientation="horizontal",
    )
    cb.set_ticks([v for _, v in valid_items])
    cb.set_ticklabels(
        [cfg.SUBSTITUENTS[s].get("label", s) for s, _ in valid_items],
        rotation=90,
        ha="right",
    )

    ax.tick_params(colors=fg_color, labelsize=7)
    cb.outline.set_edgecolor(fg_color)
    ax.set_title(gradient_descriptor, color=fg_color, fontsize=8, pad=6)

    fig.savefig(out_path, transparent=True, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_energy_profiles(
    df,
    substituents=None,
    energy_mode="G",
    reaction_mode=None,
    spacing=1,
    figsize=(8, 5),
    save_dir=None,
    colors=None,
    gradient_descriptor=None,
    gradient_values=None,
    smooth=True,
    n_interp=200,
    handle_size=20,
    handle_edge_width=0.8,
    right_labels=False,
    label_fontsize=9,
    right_label_x_offset=0.25,
    label_energies=False,
    value_fontsize=None,
    ylabel=None,
    show_legend=True,
    legend_title=None,
    legend_position="right",  # left | right | both | inside
    legend_right_offset=1.02,
    legend_left_offset=-0.12,
    legend_marker_size=6,
    legend_framealpha=0.0,
    dark_mode=False,
    xlim=None,
    ylim=None,
    state_png_zoom=1,
    dpi=300,
    line_colors=None,
    state_colors=None,
    plank_length=None,
    dash_gap=None,
):
    saved = []

    if energy_mode not in ("G", "E"):
        emit.both(f"WARNING: unsupported energy_mode '{energy_mode}'.")
        return []
    if reaction_mode not in ("equilibrium", None):
        emit.both(f"WARNING: unsupported reaction_mode '{reaction_mode}'.")
        return []
    if legend_position not in ("left", "right", "both", "inside"):
        emit.both(
            f"WARNING: unknown legend_position='{legend_position}'; using 'right'."
        )
        legend_position = "right"

    if substituents is None:
        substituents = df["Substituent"].unique().tolist()

    color_map = _build_color_map(
        substituents, colors, gradient_descriptor, gradient_values
    )

    if save_dir is None:
        save_dir = os.path.join(
            PathUtils.find_root_dir(cfg.ROOT_DIR_NAME), "figures/PES"
        )
    os.makedirs(save_dir, exist_ok=True)

    bg_color = "#0d1117" if dark_mode else "white"
    fg_color = "#e6edf3" if dark_mode else "black"

    ts_labels = set(cfg.TS_STATES)

    save_gradient_legend(
        substituents=substituents,
        gradient_descriptor=gradient_descriptor,
        gradient_values=gradient_values,
        out_path=f"{save_dir}/gradient_legend_{gradient_descriptor}.png",
        fg_color=fg_color,
    )

    def _row(sub):
        m = df["Substituent"] == sub
        return None if not m.any() else df.loc[m].iloc[0]

    def _states_for_ref(ref_sem):
        first = cfg.ORDER_ENTRY[0]
        if ref_sem == first:
            return list(cfg.ORDER_ENTRY)
        return [state for state in cfg.ORDER_ENTRY if state != first]

    def _value(row, ref_col, state_sem, state_col, letter):
        if ref_col == state_col:
            return 0.0
        direct = f"{ref_col}_{letter}_{state_col}"
        reverse = f"{state_col}_{letter}_{ref_col}"
        if direct in row.index and not pd.isna(row[direct]):
            return row[direct]
        if reverse in row.index and not pd.isna(row[reverse]):
            return -row[reverse]
        return np.nan

    def _style_legend_dark(leg):
        if not dark_mode or leg is None:
            return
        leg.get_frame().set_facecolor(bg_color)
        leg.get_frame().set_edgecolor(fg_color)
        for t in leg.get_texts():
            t.set_color(fg_color)
        if leg.get_title():
            leg.get_title().set_color(fg_color)

    def _render(energy_by_sub, filename, letter, states):
        state_cols = [cfg.COLUMN_PREFIX[state] for state in states]
        x_positions = np.arange(len(state_cols)) * spacing

        fig, ax = plt.subplots(figsize=figsize)
        if dark_mode:
            fig.patch.set_facecolor(bg_color)
            ax.set_facecolor(bg_color)

        curve_ends = []

        for sub in substituents:
            energies = energy_by_sub.get(sub)
            if energies is None:
                emit.log(f"Substituent '{sub}' not found.")
                continue
            if not any(np.isfinite(e) for e in energies):
                emit.log(
                    f"WARNING: substituent '{sub}' has no finite energies; skipping."
                )
                continue

            color = color_map.get(sub, fg_color)
            finite_pairs = [
                (x, y) for x, y in zip(x_positions, energies) if np.isfinite(y)
            ]
            if len(finite_pairs) < 2:
                continue
            xs = np.array([p[0] for p in finite_pairs])
            ys = np.array([p[1] for p in finite_pairs])

            if smooth and _Pchip is not None and len(xs) >= 3:
                x_fine = np.linspace(xs[0], xs[-1], n_interp)
                y_fine = _Pchip(xs, ys)(x_fine)
            else:
                x_fine, y_fine = xs, ys

            ax.plot(x_fine, y_fine, color=color, linewidth=1, zorder=2)
            if handle_size and handle_size > 0:
                ax.scatter(
                    xs,
                    ys,
                    s=handle_size,
                    facecolor=color,
                    edgecolor=fg_color,
                    linewidth=handle_edge_width,
                    zorder=3,
                )

            if label_energies:
                for x, y in zip(xs, ys):
                    ax.annotate(
                        f"{y:.2f}",
                        (x, y),
                        textcoords="offset points",
                        xytext=(0, 8),
                        ha="center",
                        fontsize=value_fontsize or 8,
                        color=color,
                    )

            sub_label = cfg.SUBSTITUENTS.get(sub, {}).get("label", sub)
            curve_ends.append(
                (sub_label, color, float(ys[1]), float(ys[-2]))
            )  # second from the start, one before the last
        if right_labels and curve_ends:
            x_end = x_positions[-1]
            ends_desc = sorted(curve_ends, key=lambda t: -t[3])
            y_lo, y_hi = ax.get_ylim()
            min_gap = (y_hi - y_lo) * 0.035 if (y_hi - y_lo) > 0 else 1.0
            adjusted = []
            for _, _, _, y_end in ends_desc:
                y_adj = y_end if not adjusted else min(y_end, adjusted[-1] - min_gap)
                adjusted.append(y_adj)
            for (sub, color, _, y_end), y_adj in zip(ends_desc, adjusted):
                if abs(y_adj - y_end) > min_gap * 0.1:
                    ax.plot(
                        [x_end, x_end + right_label_x_offset * spacing * 0.5],
                        [y_end, y_adj],
                        color=color,
                        linewidth=0.5,
                        alpha=0.5,
                    )
                ax.text(
                    x_end + right_label_x_offset * spacing,
                    y_adj,
                    sub,
                    color=color,
                    fontsize=label_fontsize,
                    va="center",
                    ha="left",
                    fontweight="bold",
                )

        if show_legend and curve_ends:
            legend_kwargs = dict(
                framealpha=legend_framealpha,
                fontsize=label_fontsize,
                title=legend_title,
            )

            by_first = sorted(curve_ends, key=lambda t: -t[2])
            handles_left = [
                Line2D(
                    [0],
                    [0],
                    color=color,
                    linewidth=1.5,
                    marker="o",
                    markersize=legend_marker_size,
                    markeredgecolor=fg_color,
                    label=sub,
                )
                for sub, color, _, _ in by_first
            ]

            by_last = sorted(curve_ends, key=lambda t: -t[3])
            handles_right = [
                Line2D(
                    [0],
                    [0],
                    color=color,
                    linewidth=1.5,
                    marker="o",
                    markersize=legend_marker_size,
                    markeredgecolor=fg_color,
                    label=sub,
                )
                for sub, color, _, _ in by_last
            ]

            if legend_position in ("left", "both"):
                leg_left = ax.legend(
                    handles=handles_left,
                    loc="center right",
                    bbox_to_anchor=(legend_left_offset, 0.4),
                    markerfirst=False,
                    **legend_kwargs,
                )
                ax.add_artist(leg_left)
                _style_legend_dark(leg_left)

            if legend_position == "right":
                leg = ax.legend(
                    handles=handles_right,
                    loc="center left",
                    bbox_to_anchor=(legend_right_offset, 0.4),
                    **legend_kwargs,
                )
                _style_legend_dark(leg)
            elif legend_position == "both":
                leg = ax.legend(
                    handles=handles_right,
                    loc="center left",
                    bbox_to_anchor=(legend_right_offset, 0.4),
                    **legend_kwargs,
                )
                _style_legend_dark(leg)
            elif legend_position == "inside":
                leg = ax.legend(handles=handles_right, loc="best", **legend_kwargs)
                _style_legend_dark(leg)

        ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
        ax.tick_params(axis="y", colors=fg_color)
        ylab = ylabel or (
            r"$\Delta G$ (kcal/mol)" if letter == "G" else r"$\Delta E$ (kcal/mol)"
        )
        ax.set_ylabel(ylab, color=fg_color)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color(fg_color)
        ax.spines["bottom"].set_color(fg_color)

        ax.annotate(
            "",
            xy=(1.02, 0),
            xytext=(0.98, 0),
            xycoords="axes fraction",
            textcoords="axes fraction",
            arrowprops=dict(arrowstyle="->", color=fg_color, lw=1.0),
            annotation_clip=False,
        )
        ax.annotate(
            "",
            xy=(0, 1.02),
            xytext=(0, 0.98),
            xycoords="axes fraction",
            textcoords="axes fraction",
            arrowprops=dict(arrowstyle="->", color=fg_color, lw=1.0),
            annotation_clip=False,
        )

        pics_root = os.path.join(
            PathUtils.find_root_dir(cfg.ROOT_DIR_NAME), cfg.STATE_PICS_DIR
        )
        for x, state_sem in zip(x_positions, states):
            ax.text(
                x,
                -0.06,
                cfg.COLUMN_PREFIX[state_sem],
                transform=ax.get_xaxis_transform(),
                ha="center",
                va="top",
                fontsize=10,
                color=fg_color,
            )
            pic_path = os.path.join(pics_root, f"{cfg.STATE_FOLDERS[state_sem]}.png")
            if not os.path.exists(pic_path):
                emit.log(f"WARNING: image not found: {pic_path}")
                continue
            try:
                img = plt.imread(pic_path)
            except Exception as e:
                emit.log(f"WARNING: could not load {pic_path}: {e}")
                continue
            ax.add_artist(
                AnnotationBbox(
                    OffsetImage(img, zoom=state_png_zoom),
                    (x, -0.13),
                    xycoords=ax.get_xaxis_transform(),
                    frameon=False,
                    box_alignment=(0.5, 1.0),
                    annotation_clip=False,
                )
            )

        if xlim is not None:
            ax.set_xlim(*xlim)
        elif right_labels:
            ax.set_xlim(
                x_positions[0] - 0.3 * spacing,
                x_positions[-1] + (right_label_x_offset + 1.2) * spacing,
            )

        if ylim is not None:
            ax.set_ylim(*ylim)

        plt.tight_layout()
        fig.subplots_adjust(bottom=0.28)
        path = os.path.join(save_dir, filename)
        fig.savefig(path, dpi=dpi, bbox_inches="tight")
        emit.log(f"Saved: {path}")
        saved.append(filename)
        plt.close(fig)
        return fig, ax

    def _per_reference(ref_sem, letter):
        states = _states_for_ref(ref_sem)
        ref_col = cfg.COLUMN_PREFIX[ref_sem]
        energy_by_sub = {}
        for sub in substituents:
            row = _row(sub)
            if row is None:
                continue
            energy_by_sub[sub] = [
                _value(row, ref_col, s, cfg.COLUMN_PREFIX[s], letter) for s in states
            ]
        return _render(
            energy_by_sub,
            f"profile_{ref_col}_{letter}_{gradient_descriptor}.png",
            letter,
            states,
        )

    def _equilibrium():
        eq = cfg.STATES_IN_EQUILIBRIUM
        if len(eq) < 2:
            emit.both(f"WARNING: STATES_IN_EQUILIBRIUM needs ≥2 states.")
            return None
        base_sem = eq[0]
        if base_sem not in cfg.STATES:
            emit.both(f"WARNING: base equilibrium state '{base_sem}' not in STATES.")
            return None
        base_col = cfg.COLUMN_PREFIX[base_sem]
        states = _states_for_ref(base_sem)
        present_eq = [s for s in eq if s in states]
        if len(present_eq) < 2:
            emit.both(f"WARNING: <2 equilibrium states in ORDER_ENTRY.")
            return None

        energy_by_sub = {}
        for sub in substituents:
            row = _row(sub)
            if row is None:
                continue
            raw = [_value(row, base_col, s, cfg.COLUMN_PREFIX[s], "G") for s in states]
            ref_vals = [raw[states.index(s)] for s in present_eq]
            eq_ref = np.nanmin(ref_vals)
            energy_by_sub[sub] = [v - eq_ref for v in raw]
        return _render(
            energy_by_sub,
            f"profile_equilibrium_G_{gradient_descriptor}.png",
            "G",
            states,
        )

    results = []
    for ref_sem in cfg.ORDER_ENTRY:
        if ref_sem in ts_labels:
            continue
        results.append(_per_reference(ref_sem, energy_mode))

    if reaction_mode == "equilibrium":
        eq_fig = _equilibrium()
        if eq_fig is not None:
            results.append(eq_fig)

    if saved:
        emit.terminal(f"Saved: {', '.join(saved)}")

    return results


SIGMA_COLOR = "#28580d"
SIGMA_PART_COLOR = "#7d9627"
EHL_COLOR = "#7c3aed"
MO_COLOR = "#ff0088"
PAIR_COLOR = "#06b6d4"
UNRESOLVED_COLOR = "#363645"
CLASSICAL_POOL = {"sigma_p-H", "E_HL"}


def _is_finite(v):
    if v is None:
        return False
    try:
        return bool(np.isfinite(v))
    except (TypeError, ValueError):
        return False


def _parse_pair_key(k):
    if isinstance(k, str):
        parts = k.split("+", 1)
        return tuple(parts) if len(parts) == 2 else (k,)
    if isinstance(k, (list, tuple)):
        return tuple(k)
    return (k,)


def _cell_data(st):
    q2_single = st.get("q2_single") or {}
    q2_pair_raw = st.get("q2_pair") or {}
    q2_pair = {_parse_pair_key(k): v for k, v in q2_pair_raw.items()}

    bp_name = st.get("best_pair_name")
    if bp_name is not None:
        bp_name = _parse_pair_key(bp_name)

    return {
        "sigma_q2": q2_single.get("sigma_p-H"),
        "best_single_name": st.get("best_single_name"),
        "best_single_q2": st.get("best_single_q2"),
        "best_pair_name": bp_name,
        "best_pair_q2": st.get("best_pair_q2"),
        "q2_single": q2_single,
        "q2_pair": q2_pair,
    }


def _is_resolved(data, winner, thr, allow_bivariate):
    if winner == "pair":
        v = data.get("best_pair_q2")
        return _is_finite(v) and v >= thr

    v = data.get("best_single_q2")
    return _is_finite(v) and v >= thr


def _desc_label(name, maxlen=12):
    if not name:
        return "-"
    if name == "sigma_p-H":
        return "sig"
    if name == "E_HL":
        return "HL"
    if name == "E_OU":
        return "OU"
    if name.startswith("rho_substituent_"):
        return name.replace("rho_substituent_", "subs_").replace("_like", "")
    if name.startswith("rho_"):
        return name.replace("rho_", "").replace("_like", "")
    if name.startswith("resonance_shift_"):
        return name.replace("resonance_shift_", "res_")
    return name[:maxlen]


def _q_text(data, allow_bivariate):
    def fmt(v):
        return f"{v:.2f}" if _is_finite(v) else "-"

    lines = [f"sig {fmt(data.get('sigma_q2'))}"]
    bs_name = data.get("best_single_name")
    bs_q2 = data.get("best_single_q2")

    if bs_name and bs_name != "sigma_p-H" and _is_finite(bs_q2):
        lines.append(f"{_desc_label(bs_name)} {fmt(bs_q2)}")

    if allow_bivariate:
        bp_q2 = data.get("best_pair_q2")
        bp_name = data.get("best_pair_name")

        if _is_finite(bp_q2):
            comp_str = ""
            if bp_name and isinstance(bp_name, tuple) and len(bp_name) == 2:
                d1 = _desc_label(bp_name[0])
                d2 = _desc_label(bp_name[1])

                if len(d1) + len(d2) > 8:
                    comp_str = f"({d1}+\n{d2})"
                else:
                    comp_str = f"({d1}+{d2})"

            if _is_finite(bs_q2) and bp_q2 < bs_q2:
                lines.append(f"bi{comp_str} {fmt(bp_q2)} [v]")
            else:
                lines.append(f"bi{comp_str} {fmt(bp_q2)}")
        else:
            lines.append("bi -")

    return "\n".join(lines)


def _cell_winner(data, sig_jump, sig_indep, resolved_thr, allow_bivariate):
    def _r2(v):
        return round(v, 2) if _is_finite(v) else np.nan

    bs_q2 = _r2(data.get("best_single_q2"))
    bp_q2 = _r2(data.get("best_pair_q2")) if allow_bivariate else None

    if allow_bivariate and _is_finite(bp_q2) and _is_finite(bs_q2):
        # ONLY bivariate wins if margin is large enough
        if (bp_q2 - bs_q2) >= sig_jump:
            return "pair"

    sigma_q2 = _r2(data.get("sigma_q2"))
    bs_name = data.get("best_single_name")

    if bs_name == "sigma_p-H":
        return "sigma"

    if (
        _is_finite(sigma_q2)
        and _is_finite(bs_q2)
        and abs(sigma_q2 - bs_q2) <= sig_indep
    ):
        return "split"

    if bs_name == "E_HL":
        return "ehl"
    if bs_name is not None:
        return "mo"
    return None


def _fill_spec(winner, bs_name, resolved):
    if not resolved:
        return ("single", UNRESOLVED_COLOR)
    if winner == "pair":
        return ("single", PAIR_COLOR)
    if winner == "split":
        second_color = EHL_COLOR if bs_name == "E_HL" else MO_COLOR
        return ("split", SIGMA_COLOR, second_color)
    if winner == "sigma":
        return ("single", SIGMA_COLOR)
    if winner == "ehl":
        return ("single", EHL_COLOR)
    if winner == "mo":
        return ("single", MO_COLOR)
    return ("single", UNRESOLVED_COLOR)


def _border_spec(resolved, winner, bs_name):
    if resolved:
        return None
    if winner == "split":
        second_color = EHL_COLOR if bs_name == "E_HL" else MO_COLOR
        return ("split", SIGMA_COLOR, second_color, 3)
    if winner == "pair":
        return ("single", PAIR_COLOR, 3)
    if winner == "ehl":
        return ("single", EHL_COLOR, 3)
    if winner == "mo":
        return ("single", MO_COLOR, 3)
    return ("single", SIGMA_COLOR, 3)


def _draw_ax_cell(ax, x, y, w, h, fill, border):
    if fill[0] == "single":
        ax.add_patch(
            plt.Rectangle(
                (x, y), w, h, facecolor=fill[1], edgecolor="none", linewidth=0
            )
        )
    else:
        _, c1, c2 = fill
        ax.add_patch(
            plt.Rectangle((x, y), w / 2, h, facecolor=c1, edgecolor="none", linewidth=0)
        )
        ax.add_patch(
            plt.Rectangle(
                (x + w / 2, y), w / 2, h, facecolor=c2, edgecolor="none", linewidth=0
            )
        )
    if border is None:
        return
    if border[0] == "single":
        _, color, lw = border
        ax.add_patch(
            plt.Rectangle((x, y), w, h, facecolor="none", edgecolor=color, linewidth=lw)
        )
        return
    _, c1, c2, lw = border
    ax.add_patch(
        plt.Rectangle((x, y), w, h, facecolor="none", edgecolor=c1, linewidth=lw)
    )
    mx = x + w / 2
    ax.plot(
        [mx, x + w], [y + h, y + h], color=c2, lw=lw, solid_capstyle="round", zorder=10
    )
    ax.plot(
        [x + w, x + w], [y + h, y], color=c2, lw=lw, solid_capstyle="round", zorder=10
    )
    ax.plot([x + w, mx], [y, y], color=c2, lw=lw, solid_capstyle="round", zorder=10)


def _draw_fig_cell(fig, x, y, w, h, fill, border, bg_color):
    if fill[0] == "single":
        fig.add_artist(
            plt.Rectangle(
                (x, y),
                w,
                h,
                facecolor=fill[1],
                edgecolor="none",
                linewidth=0,
                transform=fig.transFigure,
            )
        )
    else:
        _, c1, c2 = fill
        fig.add_artist(
            plt.Rectangle(
                (x, y),
                w / 2,
                h,
                facecolor=c1,
                edgecolor="none",
                linewidth=0,
                transform=fig.transFigure,
            )
        )
        fig.add_artist(
            plt.Rectangle(
                (x + w / 2, y),
                w / 2,
                h,
                facecolor=c2,
                edgecolor="none",
                linewidth=0,
                transform=fig.transFigure,
            )
        )
    if border is None:
        fig.add_artist(
            plt.Rectangle(
                (x, y),
                w,
                h,
                facecolor="none",
                edgecolor=bg_color,
                linewidth=1.5,
                transform=fig.transFigure,
            )
        )
        return
    if border[0] == "single":
        _, color, lw = border
        fig.add_artist(
            plt.Rectangle(
                (x, y),
                w,
                h,
                facecolor="none",
                edgecolor=color,
                linewidth=lw,
                transform=fig.transFigure,
            )
        )
        return
    _, c1, c2, lw = border
    fig.add_artist(
        plt.Rectangle(
            (x, y),
            w,
            h,
            facecolor="none",
            edgecolor=c1,
            linewidth=lw,
            transform=fig.transFigure,
        )
    )
    mx = x + w / 2
    for xs, ys in (
        ([mx, x + w], [y + h, y + h]),
        ([x + w, x + w], [y + h, y]),
        ([x + w, mx], [y, y]),
    ):
        fig.add_artist(
            Line2D(
                xs,
                ys,
                color=c2,
                lw=lw,
                solid_capstyle="round",
                transform=fig.transFigure,
            )
        )


def plot_gate_matrix(
    json_path,
    stage_idx=0,
    allow_bivariate=True,
    save_file=None,
    figsize=(10, 8),
    dark_mode=True,
    reagents_include=False,
):
    bg_color = "#0d1117" if dark_mode else "white"

    with open(json_path) as f:
        data = json.load(f)

    stages = data["stages"]
    if not (0 <= stage_idx < len(stages)):
        raise ValueError(
            f"stage_idx={stage_idx} out of range for {len(stages)} stage(s)"
        )

    thresholds = data.get("thresholds", {})
    sig_jump = thresholds.get("signature_jump", 0.30)
    sig_indep = thresholds.get("signature_independence", 0.15)
    resolved_thr = thresholds.get("resolved", 0.5)

    stage = stages[stage_idx]
    stage_name = stage["name"]
    per_target = {r["target"]: r for r in stage["results"]}

    states = (
        list(cfg.ORDER_ENTRY)
        if reagents_include
        else [s for s in cfg.ORDER_ENTRY if s != "REAG"]
    )
    idx = {s: i for i, s in enumerate(states)}
    n = len(states)

    cells, non_pairwise = {}, []
    for target, st in per_target.items():
        pair = cfg.TARGET_TO_STATES.get(target)
        if pair is None:
            if target != "REAG":
                non_pairwise.append((target, st))
            continue
        ref, fwd = pair
        if ref not in idx or fwd not in idx:
            if "REAG" not in (ref, fwd):
                non_pairwise.append((target, st))
            continue
        i, j = idx[ref], idx[fwd]
        if i == j:
            continue
        if i < j:
            i, j = j, i
        cells.setdefault((i, j), st)

    fig, ax = plt.subplots(figsize=figsize)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(-0.5, n - 0.5)
    ax.set_aspect("equal")
    ax.invert_yaxis()

    for (i, j), st in cells.items():
        data_cell = _cell_data(st)
        winner = _cell_winner(
            data_cell, sig_jump, sig_indep, resolved_thr, allow_bivariate
        )
        resolved = _is_resolved(data_cell, winner, resolved_thr, allow_bivariate)
        bs_name = data_cell.get("best_single_name")

        fill = _fill_spec(winner, bs_name, resolved)
        border = _border_spec(resolved, winner, bs_name)
        _draw_ax_cell(ax, j - 0.5, i - 0.5, 1, 1, fill, border)
        ax.text(
            j,
            i,
            _q_text(data_cell, allow_bivariate),
            ha="center",
            va="center",
            fontsize=9,
            color="white",
        )

    for i in range(n):
        ax.add_patch(
            plt.Rectangle(
                (i - 0.5, i - 0.5),
                1,
                1,
                facecolor="#141329",
                edgecolor=bg_color,
                linewidth=2,
            )
        )
        ax.text(i, i, "-", ha="center", va="center", fontsize=14, color="#52a0e9")

    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(
        [cfg.COLUMN_PREFIX[s] for s in states],
        rotation=0,
        ha="right",
        color="white",
        fontsize=12,
    )
    ax.set_yticklabels(
        [cfg.COLUMN_PREFIX[s] for s in states], color="white", fontsize=12
    )

    if allow_bivariate:
        legend_items = [
            (SIGMA_COLOR, "sigma best"),
            (EHL_COLOR, "E_HL best"),
            (MO_COLOR, "site density best"),
            (PAIR_COLOR, f"pair wins by >={sig_jump:.2f}"),
            (UNRESOLVED_COLOR, "unresolved (border = best family)"),
        ]
        legend_title = f"{stage_name} (bivariate allowed)"
        footer = (
            f"Cell text: sig, then best single (if not sigma), then best pair. "
            f"Split = |sig - best| <= {sig_indep:.2f}. "
            f"Pair wins only if margin over best single >= {sig_jump:.2f}."
        )
    else:
        legend_items = [
            (SIGMA_COLOR, "sigma best"),
            (EHL_COLOR, "E_HL best"),
            (MO_COLOR, "site density best"),
            (UNRESOLVED_COLOR, "unresolved (border = best family)"),
        ]
        legend_title = f"{stage_name} (univariate only)"
        footer = (
            f"Cell text: sig, then best single. "
            f"Split = |sig - best single| <= {sig_indep:.2f}."
        )

    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor=bg_color)
        for c, _ in legend_items
    ]
    leg = ax.legend(
        handles,
        [label for _, label in legend_items],
        loc="upper left",
        bbox_to_anchor=(1.02, 1),
        frameon=False,
        title=legend_title,
        fontsize=10,
        labelcolor="white",
    )
    leg.get_title().set_color("white")
    for text in leg.get_texts():
        text.set_color("white")
    ax.text(
        0.5,
        -0.08,
        footer,
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=9,
        color="white",
    )

    if non_pairwise:
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        legend_bbox = leg.get_window_extent(renderer).transformed(
            fig.transFigure.inverted()
        )
        p0 = ax.transData.transform((0, 0))
        p1 = ax.transData.transform((1, 1))
        cell_w = abs(p1[0] - p0[0]) / fig.bbox.width
        cell_h = abs(p1[1] - p0[1]) / fig.bbox.height
        x0 = legend_bbox.x0
        y_top = legend_bbox.y0 - 0.015

        for k, (target, st) in enumerate(non_pairwise):
            y0 = y_top - (k + 1) * cell_h - k * 0.008
            data_cell = _cell_data(st)
            winner = _cell_winner(
                data_cell, sig_jump, sig_indep, resolved_thr, allow_bivariate
            )
            resolved = _is_resolved(data_cell, winner, resolved_thr, allow_bivariate)
            bs_name = data_cell.get("best_single_name")

            fill = _fill_spec(winner, bs_name, resolved)
            border = _border_spec(resolved, winner, bs_name)
            _draw_fig_cell(fig, x0, y0, cell_w, cell_h, fill, border, bg_color)
            fig.text(
                x0 + cell_w / 2,
                y0 + cell_h / 2,
                _q_text(data_cell, allow_bivariate),
                ha="center",
                va="center",
                fontsize=7,
                color="white",
            )
            fig.text(
                x0 + cell_w / 2,
                y0 + cell_h + 0.02,
                target,
                ha="center",
                va="center",
                fontsize=11,
                family="monospace",
                color="white",
            )

    if dark_mode:
        fig.patch.set_facecolor(bg_color)
        ax.set_facecolor(bg_color)

    plt.tight_layout()
    if save_file:
        fig.savefig(save_file, dpi=300, bbox_inches="tight")
        emit.both(f"Saved: {emit.short(save_file)}")
        plt.close(fig)
    return fig, ax


def plot_gate_pair(json_path, stage_idx=0, save_dir=None, basename=None, **kwargs):
    if save_dir is None:
        save_dir = os.path.dirname(os.path.abspath(json_path))
    if basename is None:
        basename = f"gate_stage_{stage_idx}"

    plot_gate_matrix(
        json_path,
        stage_idx=stage_idx,
        allow_bivariate=False,
        save_file=os.path.join(save_dir, f"{basename}_univariate.png"),
        **kwargs,
    )
    plot_gate_matrix(
        json_path,
        stage_idx=stage_idx,
        allow_bivariate=True,
        save_file=os.path.join(save_dir, f"{basename}_bivariate.png"),
        **kwargs,
    )

    plot_gate_matrix(
        json_path,
        stage_idx=stage_idx,
        allow_bivariate=False,
        save_file=os.path.join(save_dir, f"{basename}_univariate_REAG.png"),
        reagents_include=True,
        **kwargs,
    )
    plot_gate_matrix(
        json_path,
        stage_idx=stage_idx,
        allow_bivariate=True,
        save_file=os.path.join(save_dir, f"{basename}_bivariate_REAG.png"),
        reagents_include=True,
        **kwargs,
    )


def plot_descriptor_correlation(
    json_path, df, save_file=None, threshold=0.85, figsize=(10, 10), dark_mode=True
):
    with open(json_path) as f:
        data = json.load(f)

    candidates = []
    for st in data["stages"]:
        if st.get("d1_candidates"):
            candidates.extend(st["d1_candidates"])
        else:
            if st.get("d1"):
                candidates.append(st["d1"])
            candidates.extend(st.get("d2_candidates", []))

    ordered = [c for c in dict.fromkeys(candidates) if c in df.columns]
    if len(ordered) < 2:
        emit.log("Correlation plot skipped: fewer than 2 usable descriptors")
        return None, None

    corr = DescriptorDiagnostics.correlation_matrix(df, ordered)
    bg = "#0d1117" if dark_mode else "white"
    fg = "#e6edf3" if dark_mode else "black"

    fig, ax = plt.subplots(figsize=figsize)
    im = ax.imshow(corr.values, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(ordered)))
    ax.set_yticks(range(len(ordered)))
    ax.set_xticklabels(ordered, rotation=90, color=fg, fontsize=8)
    ax.set_yticklabels(ordered, color=fg, fontsize=8)

    for i in range(len(ordered)):
        for j in range(len(ordered)):
            r = corr.values[i, j]
            if i != j and np.isfinite(r) and abs(r) >= threshold:
                ax.text(
                    j,
                    i,
                    f"{r:.2f}",
                    ha="center",
                    va="center",
                    fontsize=6,
                    color="white",
                    fontweight="bold",
                )

    ax.set_title(
        f"Descriptor correlation (|r| >= {threshold} shown). "
        f"σ/ρ_N_HOMO at r≈0.96 is why the second channel must be at O1, C or substituent, "
        f"not at N.",
        color=fg,
        fontsize=9,
    )
    cbar = fig.colorbar(im, ax=ax)
    cbar.ax.yaxis.set_tick_params(color=fg)
    plt.setp(cbar.ax.get_yticklabels(), color=fg)

    if dark_mode:
        fig.patch.set_facecolor(bg)
        ax.set_facecolor(bg)

    plt.tight_layout()
    if save_file:
        fig.savefig(save_file, dpi=300, bbox_inches="tight")
        emit.both(f"Saved: {emit.short(save_file)}")
        plt.close(fig)
    return fig, ax


def plot_all_gate_diagnostics(
    json_path, processed_dir, save_dir="figures/gate", dark_mode=True
):
    if not os.path.exists(json_path):
        emit.terminal("Skipping gate figures: gate_results.json not found")
        return

    os.makedirs(save_dir, exist_ok=True)

    with open(json_path) as f:
        data = json.load(f)

    for i in range(len(data.get("stages", []))):
        plot_gate_pair(json_path, stage_idx=i, save_dir=save_dir, dark_mode=dark_mode)

    try:
        df = load_data(processed_dir)
        thr = data.get("thresholds", {}).get("collinear_r", 0.7)
        plot_descriptor_correlation(
            json_path,
            df,
            save_file=os.path.join(save_dir, "descriptor_correlation.png"),
            threshold=thr,
            dark_mode=dark_mode,
        )
    except Exception as e:
        emit.terminal(f"Correlation plot skipped: {e}")
    finally:
        plt.close("all")
