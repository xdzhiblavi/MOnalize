import argparse
import os
import utils.emit as emit
import pandas as pd
from utils.utils_pipeline_controller import PipelineController, RunMode, CsvLevel
from utils.utils_plotting import plot_all_gate_diagnostics, plot_energy_profiles
import project_configuration as cfg

class EffectSeeker:

    @staticmethod
    def prepare_data(descriptors, targets, excel_file):
        df = pd.DataFrame()
        xl = pd.read_excel(excel_file)

        if "Substituent R" not in xl.columns:
            raise ValueError(
                f"Excel file '{excel_file}' has no 'Substituent R' column. "
                f"Found columns: {list(xl.columns)}"
            )
        df["Substituent"] = xl["Substituent R"].astype(str)

        missing_desc = []
        for name in descriptors:
            if name in xl.columns:
                df[name] = xl[name]
            else:
                missing_desc.append(name)
        if missing_desc:
            emit.terminal(
                f"WARNING: {len(missing_desc)} descriptor column(s) not in Excel: {', '.join(missing_desc)}"
            )
            emit.log(f"WARNING: Descriptor columns not found: {missing_desc}")

        missing_targets = []
        for name in targets:
            if name in xl.columns:
                df[name] = xl[name]
            else:
                missing_targets.append(name)
        if missing_targets:
            emit.terminal(
                f"WARNING: {len(missing_targets)} target column(s) not in Excel: {', '.join(missing_targets)}"
            )
            emit.log(f"WARNING: Target columns not found: {missing_targets}")

        for col in df.columns:
            if col != "Substituent":
                df[col] = pd.to_numeric(df[col], errors="coerce")

        present_targets = [t for t in targets if t in df.columns]
        nan_report = []
        for t in present_targets:
            n = int(df[t].isna().sum())
            if n > 0:
                nan_report.append(f"  {t}: {n} NaN(s)")

        if nan_report:
            emit.terminal(
                f"\nWARNING: Excel data has NaN in {len(nan_report)} target column(s)"
            )
            emit.log(
                "WARNING: Excel data has missing target values (rows kept, NaN preserved):"
            )
            emit.log("\n".join(nan_report))

        df.reset_index(drop=True, inplace=True)
        return df


def _parse_args():
    p = argparse.ArgumentParser()
    g = p.add_mutually_exclusive_group()
    g.add_argument(
        "--no_fallback", action="store_const", dest="mode", const=RunMode.NO_FALLBACK
    )
    g.add_argument(
        "--allow_fallback",
        action="store_const",
        dest="mode",
        const=RunMode.ALLOW_FALLBACK,
    )
    g.add_argument(
        "--superficial", action="store_const", dest="mode", const=RunMode.SUPERFICIAL
    )
    p.set_defaults(mode=RunMode.ALLOW_FALLBACK)
    return p.parse_args()

def _apply_composites(df):
    """Materialize COMPOSITE_DESCRIPTORS columns from their component columns."""
    composites = getattr(cfg, "COMPOSITE_DESCRIPTORS", {}) or {}
    for name, components in composites.items():
        if name in df.columns or not components:
            continue
        missing = [c for c in components if c not in df.columns]
        if missing:
            continue
        df[name] = sum(coeff * df[col] for col, coeff in components.items())
    return df

if __name__ == "__main__":
    args = _parse_args()
    controller = PipelineController(mode=args.mode)
    status, gate_results = controller.run()

    log_path = os.path.join(controller.processed_dir, "run.log")
    log_fh = open(log_path, "a", encoding="utf-8")
    emit.configure(log_fh, controller.root_dir)
    # plotting
    try:
        desc_path = os.path.join(controller.processed_dir, "descriptors.csv")
        gradient_values_resonance_shift_LUMO = None
        gradient_values_rho_O1_HOMO_like = None
        gradient_values_HC = None
        if os.path.exists(desc_path):
            desc_df = pd.read_csv(desc_path)
            desc_df = _apply_composites(desc_df)
            if "rho_O1_HOMO_like" in desc_df.columns:
                gradient_values_rho_O1_HOMO_like = dict(
                    zip(desc_df["Substituent"], desc_df["rho_O1_HOMO_like"])
                )
            else:
                emit.terminal(
                    f"WARNING: 'rho_O1_HOMO_like' not in descriptors.csv — gradient coloring disabled. "
                    f"Available: {list(desc_df.columns)[:20]}"
                )
            if "sigma_p-H" in desc_df.columns:
                gradient_values_HC = dict(
                    zip(desc_df["Substituent"], desc_df["sigma_p-H"])
                )
            else:
                emit.terminal(
                    f"WARNING: 'HC' not in descriptors.csv — gradient coloring disabled. "
                    f"Available: {list(desc_df.columns)[:20]}"
                )
            if "resonance_shift_LUMO" in desc_df.columns:
                gradient_values_resonance_shift_LUMO = dict(
                    zip(desc_df["Substituent"], desc_df["resonance_shift_LUMO"])
                )
            else:
                emit.terminal(
                    f"WARNING: 'resonance_shift_LUMO' not in descriptors.csv — gradient coloring disabled. "
                    f"Available: {list(desc_df.columns)[:20]}"
                )
        else:
            emit.terminal(
                f"WARNING: {desc_path} not found — gradient coloring disabled"
            )

        targets_path = os.path.join(controller.processed_dir, "targets.csv")
        if status.targets.csv_status == CsvLevel.TOLERABLE and os.path.exists(
            targets_path
        ):
            targets_df = pd.read_csv(targets_path)
            plot_energy_profiles(
                targets_df,
                energy_mode="G",
                reaction_mode="equilibrium",
                gradient_descriptor="resonance_shift_LUMO",
                gradient_values=gradient_values_resonance_shift_LUMO,
                dark_mode=True,
                legend_position="both",
                state_png_zoom=0.2
            )
            plot_energy_profiles(
                targets_df,
                energy_mode="E",
                reaction_mode=None,
                gradient_descriptor="resonance_shift_LUMO",
                gradient_values=gradient_values_resonance_shift_LUMO,
                dark_mode=True,
                legend_position="both",
                state_png_zoom=0.2
            )
            plot_energy_profiles(
                targets_df,
                energy_mode="G",
                reaction_mode="equilibrium",
                gradient_descriptor="rho_O1_HOMO_like",
                gradient_values=gradient_values_rho_O1_HOMO_like,
                dark_mode=True,
                legend_position="both",
                state_png_zoom=0.2
            )
            plot_energy_profiles(
                targets_df,
                energy_mode="E",
                reaction_mode=None,
                gradient_descriptor="rho_O1_HOMO_like",
                gradient_values=gradient_values_rho_O1_HOMO_like,
                dark_mode=True,
                legend_position="both",
                state_png_zoom=0.2
            )
            plot_energy_profiles(
                targets_df,
                energy_mode="G",
                reaction_mode="equilibrium",
                gradient_descriptor="Hammett_constants",
                gradient_values=gradient_values_HC,
                dark_mode=True,
                legend_position="both",
                state_png_zoom=0.2
            )
            plot_energy_profiles(
                targets_df,
                energy_mode="E",
                reaction_mode=None,
                gradient_descriptor="Hammett_constants",
                gradient_values=gradient_values_HC,
                dark_mode=True,
                legend_position="both",
                state_png_zoom=0.2
            )
        else:
            emit.terminal(
                f"Skipping plots: targets.csv status = {status.targets.csv_status.value}"
            )

        gate_json = os.path.join(controller.processed_dir, "gate_results.json")
        if os.path.exists(gate_json):
            plot_all_gate_diagnostics(
                gate_json,
                processed_dir=controller.processed_dir,
                save_dir="figures/matrix",
                #selection="optimal",
                dark_mode=True,
            )
        else:
            emit.terminal("Skipping gate matrix: gate_results.json not found")
    finally:
        short_log = emit.short(log_path)
        emit.reset()
        log_fh.close()

    print(f"\nRun log: {short_log}")
