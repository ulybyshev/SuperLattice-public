import argparse
from pathlib import Path
import os
import shutil
import sys
import re
import numpy as np
import matplotlib.pyplot as plt


def pbr(message: str):
    print(f"\033[1;31m{message}\033[0m")

def pbg(message: str):
    print(f"\033[1;32m{message}\033[0m")

def setup_and_validate_files(files):
    number_of_files = len(files)
    print(f"Number of files found: {number_of_files}")
    if number_of_files == 0:
        sys.exit("No files found! Program stopped")

def get_num_lines(file_path):
    pattern = re.compile(r'^\s*\d+\s+\d+\s*$')
    counting = False
    num_lines = 0
    
    with open(file_path, 'r') as file:
        for line in file:
            stripped = line.strip()
            
            if counting and pattern.match(stripped):
                # Found the end of this block (start of next block)
                return num_lines - 2
            
            if stripped and pattern.match(stripped) and not counting:
                counting = True
                
            if counting:
                num_lines += 1
    
    # If still counting at EOF, we found the last (or only) block
    if counting:
        return num_lines - 2

    raise LookupError(f"No block was identified for {file_path}.")

def show_progress_bar(current, total, bar_length=50, prefix='Progress'):
    if current % max(1, total // 100) != 0 and current != total:
        return

    percent = current / total
    filled = int(bar_length * percent)
    bar = '█' * filled + '-' * (bar_length - filled)
    print(f'\r{prefix}: [{bar}] {current}/{total} ({percent:.1%})', end='', flush=True)
    
    if current == total:
        print()

def get_first_sim_folder(base_path, pattern):
    """Get the first folder matching the pattern."""
    base_dir = Path(base_path)
    matching_folders = list(base_dir.glob(pattern))
    if matching_folders:
        return matching_folders[0].name
    raise ValueError(f"No folders matching pattern '{pattern}' found in {base_path}")

def find_general_log(sim_dir):
    for name in ("general_log", "general_log.txt"):
        candidate = Path(sim_dir) / name
        if candidate.is_file():
            return str(candidate)
    return None

def has_qmc_bin0(sim_dir):
    for name in ("qmc_bin0.txt", "qmc_bin0"):
        if (Path(sim_dir) / name).is_file():
            return True
    return False

def find_sim_run_dir(sim_path, sim_folder_pattern):
    sim_path = Path(sim_path)
    if find_general_log(sim_path) and has_qmc_bin0(sim_path):
        return str(sim_path)

    matching_folders = list(sim_path.glob(sim_folder_pattern))
    for folder in matching_folders:
        if folder.is_dir() and find_general_log(folder) and has_qmc_bin0(folder):
            return str(folder)

    raise ValueError(
        "No simulation run folder found. Expected a folder with general_log(.txt) and qmc_bin0.txt."
    )

def detect_patterns(sim_path, sim_folder_pattern, run_dir=None):
    if run_dir is None:
        run_dir = sim_path

    find_patterns_in = Path(run_dir)
    all_files = list(find_patterns_in.glob("qmc_bin_averages1_*"))
    all_files += list(find_patterns_in.glob("qmc_bin_averages_*"))
    print("Searching in:", find_patterns_in)
    print("Files found:", [f.name for f in all_files])
    patterns = []
    for file in all_files:
        filename = file.name

        if "av_sign" in filename or "ED_equal_time" in filename:
            continue

        if "averages1_" in filename:
            filename = filename.replace("averages1_", "averages_")
        if "averages_" in filename:
            filename = filename.replace("averages_", "averages*")
        if Path(sim_path) != Path(run_dir):
            patterns.append(f"{sim_folder_pattern}/{filename}")
        else:
            patterns.append(filename)

    if not patterns:
        raise ValueError("No valid file patterns detected! Please provide --file_structure argument.")
    return patterns

def observable_name_from_pattern(pattern):
    filename = Path(pattern).name
    name = re.sub(r"^qmc_bin_averages\*?_?", "", filename)
    name = re.sub(r"\.txt$", "", name)
    name = name.lstrip("_*")
    return name or "observable"
  
def make_dir(directoryName, reanalyze: bool):
    if reanalyze and os.path.exists(directoryName):
        shutil.rmtree(directoryName)
        os.makedirs(directoryName, exist_ok=True)
        return True
    if not os.path.exists(directoryName):
        os.makedirs(directoryName, exist_ok=True)
        return True
    return False


def trace_spgf(all_data, n_tau):
    all_data = np.asarray(all_data)
    
    if all_data.ndim != 3:
        raise ValueError(
            f"trace_spgf expects all_data with shape (Nbin, n_k, m*l*Ntau), got {all_data.shape}."
        )

    comp_dim = all_data.shape[2]
    
    if comp_dim % n_tau != 0:
        raise ValueError(
            f"Last dimension ({comp_dim}) is not divisible by n_tau ({n_tau})."
        )
        
    n_ml = comp_dim // n_tau
    all_data = all_data.reshape(all_data.shape[0], all_data.shape[1], n_ml, n_tau)
    
    all_data = 0.5 * np.sum(all_data, axis=2)
    return all_data

#no trace over spin
def trace_spgf_no_spin(all_data, n_tau):
    all_data = np.asarray(all_data)
    
    if all_data.ndim != 3:
        raise ValueError(
            f"trace_spgf expects all_data with shape (Nbin, n_k, m*l*Ntau), got {all_data.shape}."
        )

    comp_dim = all_data.shape[2]
    
    if comp_dim % n_tau != 0:
        raise ValueError(
            f"Last dimension ({comp_dim}) is not divisible by n_tau ({n_tau})."
        )
        
    n_ml = comp_dim // n_tau
    all_data = all_data.reshape(all_data.shape[0], all_data.shape[1], n_ml, n_tau)

    half = n_ml // 2

    first_half  = all_data[:, :, :half, :]
    second_half = all_data[:, :, half:, :]

    trace_first  = np.sum(first_half, axis=2)
    trace_second = np.sum(second_half, axis=2)

    # Option B: flatten back into last axis (like original style)
    all_data = np.concatenate([trace_first, trace_second], axis=2)

    return all_data

def update_sac_params(sim_path):
    base = Path(sim_path) / "ANALYSIS"
    
    # Iteriere direkt über die Quelldateien
    for src in base.joinpath(".SAC_PARAMS").glob("parameter_an_cont_*.txt"):
        # Extrahiere Observable-Name: "parameter_an_cont_X.txt" -> "X"
        obs_dir = base / src.stem.split("parameter_an_cont_")[-1]

        if obs_dir.exists():
            # Die "Einzeiler"-Logik: Nimm alle Unterordner, ODER (wenn leer) den Ordner selbst
            targets = [d for d in obs_dir.iterdir() if d.is_dir()] or [obs_dir]
            
            for tgt in targets:
                shutil.copy2(src, tgt)
                print(f"Updated: {tgt / src.name}")
                
def update_sac_scripts(path, include):
    base_path = Path(path)
    if not base_path.exists():
        raise FileNotFoundError(f"Path does not exist: {path}")

    script_paths = sorted(base_path.rglob("run_ana_cont_script.sh"))
    if not script_paths:
        raise FileNotFoundError(f"No run_ana_cont_script.sh files found under {path}")

    max_age_diff_seconds = 3600

    for script_path in script_paths:
        with open(script_path, "r") as f:
            lines = f.readlines()

        logs_dir = None
        input_corr_idx = None
        checkpoint_idx = None

        for idx, line in enumerate(lines):
            if "-logs" in line:
                match = re.search(r"-logs\s+(\S+)", line)
                if match:
                    logs_dir = match.group(1)
            if "-AC_input_corr" in line:
                input_corr_idx = idx
            if "-AC_checkpoint" in line:
                checkpoint_idx = idx

        if include:
            if input_corr_idx is None:
                raise ValueError(f"No -AC_input_corr found in {script_path}")

        if logs_dir is None:
            raise ValueError(f"No -logs entry found in {script_path}")

        if include:
            logs_path = Path(logs_dir)
            if not logs_path.is_absolute():
                logs_path = script_path.parent / logs_path
            checkpoint_path = logs_path / "checkpoint.txt"
            log_file_path = logs_path / "analytical_continuation_model_log.txt"

            if not checkpoint_path.is_file():
                raise FileNotFoundError(f"Checkpoint file not found: {checkpoint_path}")
            if not log_file_path.is_file():
                raise FileNotFoundError(f"Log file not found: {log_file_path}")
            checkpoint_mtime = checkpoint_path.stat().st_mtime
            log_mtime = log_file_path.stat().st_mtime
            if abs(checkpoint_mtime - log_mtime) > max_age_diff_seconds:
                raise ValueError(
                    "Checkpoint and log files are not approximately the same age: "
                    f"{checkpoint_path} vs {log_file_path}"
                )

            if lines[input_corr_idx].rstrip().endswith("&"):
                    lines[input_corr_idx] = re.sub(r"\s*&\s*$", " \\\\\n", lines[input_corr_idx])
            elif not lines[input_corr_idx].rstrip().endswith("\\"):
                lines[input_corr_idx] = lines[input_corr_idx].rstrip() + " \\\n"

            checkpoint_line = f"\t -AC_checkpoint {checkpoint_path} &\n"
            if checkpoint_idx is not None:
                lines[checkpoint_idx] = checkpoint_line
            else:
                lines.insert(input_corr_idx + 1, checkpoint_line)
        else:
            if checkpoint_idx is not None:
                lines.pop(checkpoint_idx)

            last_idx = None
            for idx in range(len(lines) - 1, -1, -1):
                if lines[idx].strip():
                    last_idx = idx
                    break

            if last_idx is not None:
                if lines[last_idx].rstrip().endswith("\\"):
                    lines[last_idx] = re.sub(r"\s*\\\s*$", " &", lines[last_idx]) + "\n"
                elif not lines[last_idx].rstrip().endswith("&"):
                    lines[last_idx] = lines[last_idx].rstrip() + " &\n"

        with open(script_path, "w") as f:
            f.writelines(lines)

        print(f"Updated: {script_path}")


def _overwrite_default_param_placeholders(parameter_file_path, nt, beta):
    with open(parameter_file_path, "r") as f:
        content = f.read()

    if "#NT#" in content and nt is None:
        raise ValueError(
            f"Could not create parameter file {parameter_file_path}: nt is required to replace #NT#. "
            "Provide --nt or a readable --general_log."
        )

    if "#BETA_VALUE#" in content and beta is None:
        raise ValueError(
            f"Could not create parameter file {parameter_file_path}: beta is required to replace #BETA_VALUE#. "
            "Provide a readable --general_log or pass --maxent_parameter."
        )

    if nt is not None:
        content = content.replace("#NT#", str(nt))
    if beta is not None:
        content = content.replace("#BETA_VALUE#", str(beta))

    with open(parameter_file_path, "w") as f:
        f.write(content)


def rebuild_ana_scripts(sim_path, max_ent_binary, sac_params_path=None, sl_dir=None, n_tau=None, beta=None, reanalyze=False):
    base_path = Path(sim_path)
    analysis_dir = base_path if base_path.name == "ANALYSIS" else base_path / "ANALYSIS"

    if not analysis_dir.is_dir():
        raise FileNotFoundError(f"ANALYSIS directory not found at: {analysis_dir}")

    if not max_ent_binary:
        raise ValueError("No MaxEnt binary configured. Please provide --maxent_binary.")

    fixed_param_path = None
    fixed_param_name = None
    if sac_params_path is not None:
        fixed_param_path = Path(sac_params_path)
        if not fixed_param_path.is_file():
            raise FileNotFoundError(f"Provided --maxent_parameter not found: {fixed_param_path}")
        fixed_param_name = fixed_param_path.name

    targets = []
    for data_file in analysis_dir.rglob("*.txt"):
        parent = data_file.parent
        if data_file.name != f"{parent.name}.txt":
            continue

        relative_parts = data_file.relative_to(analysis_dir).parts
        if len(relative_parts) < 3:
            continue

        observable = relative_parts[0]
        if observable in {".SAC_PARAMS", "plots"}:
            continue

        targets.append((parent, data_file, observable))

    if not targets:
        raise FileNotFoundError(
            f"No analysis data files found under {analysis_dir}. "
            "Expected files like <folder>/<folder>.txt in observable folders."
        )

    created = 0
    for current_folder, data_file_path, observable in sorted(targets, key=lambda x: str(x[0])):
        if fixed_param_path is not None:
            parameter_file_path = fixed_param_path
            parameter_file_name = fixed_param_name
        else:
            sac_params_dir = analysis_dir / ".SAC_PARAMS"
            sac_params_dir.mkdir(parents=True, exist_ok=True)

            parameter_file_name = f"parameter_an_cont_{observable}.txt"
            parameter_file_path = sac_params_dir / parameter_file_name

            if not parameter_file_path.is_file():
                if sl_dir is None:
                    raise ValueError(
                        f"Could not create {parameter_file_name}: sl_dir is required to locate the default parameter file."
                    )

                default_param_file = Path(sl_dir) / "tools" / "analysis" / "res" / "parameter_an_cont_default.txt"
                if not default_param_file.is_file():
                    raise FileNotFoundError(f"Default parameter file not found: {default_param_file}")

                shutil.copy2(default_param_file, parameter_file_path)
                _overwrite_default_param_placeholders(parameter_file_path, n_tau, beta)

        shutil.copy2(parameter_file_path, current_folder / parameter_file_name)

        logs_dir = current_folder / "logs_an_cont"
        make_dir(str(logs_dir), reanalyze=reanalyze)

        script_path = current_folder / "run_ana_cont_script.sh"
        with open(script_path, "w") as f:
            f.write(
                f"nohup {max_ent_binary} \\\n"
                f"\t -AC_parameters {current_folder / parameter_file_name} \\\n"
                f"\t -logs {logs_dir} \\\n"
                f"\t -AC_input_corr {data_file_path} &\n"
            )

        os.chmod(script_path, 0o755)
        created += 1

    pbg(f"Rebuilt {created} run_ana_cont_script.sh files under {analysis_dir}")


def plot_sac_and_gf():
    def _load_gf(path: Path):
        data = np.loadtxt(path)
        if data.ndim == 1:
            data = data.reshape(1, -1)
        if data.shape[1] < 3:
            raise ValueError(f"GF file needs at least 3 columns: {path}")
        x = data[:, 0]
        y = data[:, 1]
        yerr = data[:, 2]
        return x, y, yerr

    def _load_final_actions(path: Path):
        data = np.loadtxt(path, skiprows=1)
        if data.ndim == 1:
            data = data.reshape(1, -1)
        if data.shape[1] < 3:
            raise ValueError(f"final_actions file needs at least 3 columns: {path}")
        x_raw = data[:, 1]
        x = -np.log(x_raw)
        y = data[:, 2]
        return x, y

    def _load_spectral(path: Path):
        data = np.loadtxt(path, skiprows=2)
        if data.ndim == 1:
            data = data.reshape(1, -1)
        if data.shape[1] < 2:
            raise ValueError(f"Spectral file needs at least 2 columns: {path}")
        x = data[:, 0]
        y = data[:, 1]
        return x, y

    def _save_errorbar_plot(x, y, yerr, out_path: Path):
        plt.figure()
        plt.errorbar(x, y, yerr=yerr, fmt='o--', markersize=1, capsize=2)
        plt.yscale('log', nonpositive='clip')
        plt.tight_layout()
        plt.savefig(out_path)
        plt.close()

    def _save_line_plot(x, y, out_path: Path):
        plt.figure()
        plt.plot(x, y, linestyle='--', marker='o', markersize=1)
        plt.tight_layout()
        plt.savefig(out_path)
        plt.close()

    def _find_file_anywhere(base_dir: Path, filename: str):
        matches = [p for p in base_dir.rglob(filename) if p.is_file()]
        if not matches:
            return None
        matches.sort(key=lambda p: (len(p.parts), str(p)))
        return matches[0]

    cwd = Path.cwd()
    analysis_dir = cwd if cwd.name == "ANALYSIS" else cwd / "ANALYSIS"
    if not analysis_dir.is_dir():
        raise FileNotFoundError(
            f"ANALYSIS directory not found. Current working directory: {cwd}"
        )

    plots_dir = analysis_dir / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    skip_tokens = ("eq_time", "ED_equal_time")
    spectral_files = [
        "averaged_analytical_cont_spectral_func_peak_2nd_der.txt",
        "averaged_analytical_cont_spectral_func_sigma1_threshold.txt",
        "averaged_analytical_cont_spectral_func_sigma3_threshold.txt",
        "averaged_analytical_cont_spectral_func_sigma5_threshold.txt",
    ]

    tasks = []
    observable_dirs = sorted([d for d in analysis_dir.iterdir() if d.is_dir()])
    for observable_dir in observable_dirs:
        observable_name = observable_dir.name
        if any(token in observable_name for token in skip_tokens):
            continue

        run_dirs = sorted([d for d in observable_dir.iterdir() if d.is_dir()])
        for run_dir in run_dirs:
            dirname = run_dir.name
            gf_path = run_dir / f"{dirname}.txt"
            final_actions_path = _find_file_anywhere(run_dir, "final_actions.txt")

            if gf_path.is_file():
                tasks.append(("GF", gf_path, observable_name, dirname))

            if final_actions_path and final_actions_path.is_file():
                tasks.append(("final_actions", final_actions_path, observable_name, dirname))

            for spectral_name in spectral_files:
                spectral_path = _find_file_anywhere(run_dir, spectral_name)
                if spectral_path is None or not spectral_path.is_file():
                    continue
                tasks.append((spectral_name.replace(".txt", ""), spectral_path, observable_name, dirname))

    if not tasks:
        pbr("No plottable GF/final_actions/spectral files found.")
        return

    total_tasks = len(tasks)
    for idx, (plot_type, source_path, observable_name, dirname) in enumerate(tasks, start=1):
        try:
            if plot_type == "GF":
                x, y, yerr = _load_gf(source_path)
                out = plots_dir / f"{observable_name}_{dirname}_GF.pdf"
                _save_errorbar_plot(x, y, yerr, out)
            elif plot_type == "final_actions":
                x, y = _load_final_actions(source_path)
                out = plots_dir / f"{observable_name}_{dirname}_final_actions.pdf"
                _save_line_plot(x, y, out)
            else:
                x, y = _load_spectral(source_path)
                out = plots_dir / f"{observable_name}_{dirname}_{plot_type}.pdf"
                _save_line_plot(x, y, out)
        except Exception as exc:
            pbr(f"Could not plot {plot_type} from {source_path}: {exc}")
        finally:
            show_progress_bar(idx, total_tasks, prefix='Plotting')

    pbg(f"Finished plotting. Output directory: {plots_dir}")

def create_bootstrap_samples(all_signs, all_data, n_boot=1, seed=None):
    all_signs = np.asarray(all_signs)
    all_data = np.asarray(all_data)

    print(np.shape(all_signs))
    if all_signs.ndim != 2:
        raise ValueError(f"all_signs must have shape (n_bins,2), got {all_signs.shape}.")

    if all_data.ndim != 3:
        raise ValueError(f"all_data must have shape (n_bins, n_k, ntau), got {all_data.shape}.")

    n_bins = all_data.shape[0]
    if all_signs.shape[0] != n_bins:
        raise ValueError(
            f"Mismatched bin axis: all_signs has {all_signs.shape[0]} bins but all_data has {n_bins}."
        )

    if n_boot > n_bins:
        raise ValueError(f"n_boot ({n_boot}) cannot be larger than n_bins ({n_bins}).")

    rng = np.random.default_rng(seed)
    shuffled_indices = np.arange(n_bins)
    rng.shuffle(shuffled_indices)

    remainder = n_bins % n_boot
    if remainder != 0:
        pbr(
            f"Warning: n_bins ({n_bins}) (rebinned bins) is not divisible by n_boot ({n_boot}). "
            f"Discarding {remainder} bin(s)."
        )

    usable_bins = n_bins - remainder
    grouped_indices = shuffled_indices[:usable_bins].reshape(n_boot, usable_bins // n_boot)
    bootstrap_samples = []

    for idx in grouped_indices:
        bootstrap_samples.append((all_signs[idx,:], all_data[idx, :, :]))
    return bootstrap_samples