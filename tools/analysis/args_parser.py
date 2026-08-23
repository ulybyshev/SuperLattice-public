import argparse
import os
import re
import sys
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Optional


@dataclass
class AnalysisConfig:
    sl_dir: Optional[str]
    n_cores: int
    sim_path: str
    save_folder: Optional[str]
    reanalyze: bool
    sac_params_path: Optional[str]
    sac_params_file_name: Optional[str]
    max_ent_binary: Optional[str]
    n_tau: Optional[int]
    file_structure: Optional[str]
    sim_folder_pattern: str
    rebin_size: int
    general_log_path: Optional[str]
    update_sac_params: bool 
    n_boot: Optional[int] 
    plot: bool 
    ana_boot_sac: bool
    no_trace: bool
    no_trace_spin: bool
    include_sac_checkpoint: Optional[bool]
    remove_sac_checkpoint: Optional[bool]
    force_ana: Optional[bool]
    rebuild_ana_script: Optional[bool]
    no_sac_cov: Optional[bool]
    



def get_nt_from_general_log(general_log_path):
    if not os.path.isfile(general_log_path):
        warnings.warn(
            f"General log file not found at {general_log_path}. Could not extract n_tau from general log.",
            RuntimeWarning,
        )
        return None

    with open(general_log_path, "r") as f:
        content = f.read()
        match = re.search(r"Nt\s*=\s*(\d+)", content, re.IGNORECASE)
        if match:
            return int(match.group(1))

    warnings.warn(
        f"Could not find 'Nt' in general log file at {general_log_path}. Please provide --nt explicitly.",
        RuntimeWarning,
    )
    return None

def get_beta_from_general_log(general_log_path):
    if not os.path.isfile(general_log_path):
        warnings.warn(
            f"General log file not found at {general_log_path}. Could not extract beta from general log.",
            RuntimeWarning,
        )
        return None

    with open(general_log_path, "r") as f:
        content = f.read()
        #match = re.search(r"beta\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", content, re.IGNORECASE)
        match = re.search(r"QMC regime with beta\s*=\s*(\S+)", content) # \S+ = Alles außer Leerzeichen

        if match:
            return float(match.group(1))

    warnings.warn(
        f"Could not find 'beta' in general log file at {general_log_path}.",
        RuntimeWarning,
    )
    return None

def pick_value(cli_value, env_value=None, default=None):
    if cli_value is not None:
        return cli_value
    if env_value is not None:
        return env_value
    return default

def coerce_int(value, default):
    try:
        return int(value)
    except (TypeError, ValueError):
        return default

def normalize_cli_option_tokens(argv, option_alias_map):
    normalized_argv = []

    for token in argv:
        if token == "--":
            normalized_argv.append(token)
            continue

        if token.startswith("-") and token != "-":
            option_part, sep, value_part = token.partition("=")
            canonical_option = option_alias_map.get(option_part.lower())
            if canonical_option:
                token = f"{canonical_option}{sep}{value_part}" if sep else canonical_option

        normalized_argv.append(token)

    return normalized_argv

def parse_args_error_wrapped():
    parser = argparse.ArgumentParser(description="Analyze QMC bin data.", add_help=False)
    
  
    parser.add_argument(
        "-h",
        "--h",
        "--help",
        action="help",
        default=argparse.SUPPRESS,
        help="Show this help message and exit.",
    )
    
    parser.add_argument(
        "--no_sac_cov",
        "-no_sac_cov",
        action="store_true",
        default=False,
        help="Turn off covariance in generation of analytical continuation script."
    )


    parser.add_argument(
        "--rebuild_ana_script",
        "-rebuild_ana_script"
        "--rebuild_script"
        "-rebuild_script",
        action="store_true",
        default=False,
        help="Rebuilds the analysis script if data is present."
        )

    parser.add_argument(
        "--no_trace",
        action="store_true",
        default=False,
        help="Disable trace for SPGF completely.")
    parser.add_argument(
        "--no_trace_spin",
        action="store_true",
        default=False,
        help="Disable trace over spin for SPGF.")
    parser.add_argument(
        "--force_ana",
        action="store_true",
        default=False,
        help="Force analysis even if data is numerically instable.")
    
    
    parser.add_argument(
        "--maxent_parameter",
        "-maxent_parameter",
        type=str,
        default=None,
        help="Full path to parameter file (optional).",
    )
    parser.add_argument(
        "--maxent_binary",
        "-maxent_binary",
        type=str,
        default=None,
        help="Path to MaxEnt binary (optional).",
    )
    parser.add_argument("--sim_path", "-sim_path", type=str, default=None, help="Main simulation directory.")
    parser.add_argument("--save_folder", "-save_folder", type=str, default=None, help="Output folder for processed data.")
    parser.add_argument(
        "--sim_folder_pattern",
        "-sim_folder_pattern",
        type=str,
        default=None,
        help="Pattern to identify QMC simulation folders (default: ** for recursive search in all directories).",
    )
    parser.add_argument("--file_structure", "-file_structure", type=str, default=None, help="File pattern for QMC bin averages files.")
    parser.add_argument("--general_log", "-general_log", type=str, default=None, help="Path to a general_log file (optional).")
    parser.add_argument("--nt", "-nt", type=int, default=None, help="Number of time slices (optional).")
    parser.add_argument(
        "--reana",
        "-reana",
        "--reanalyze",
        "-reanalyze",
        "--reanalyse",
        "-reanalyse",
        "--reanalse",
        "-reanalse",
        action="store_true",
        default=None,
        dest="reanalyze",
        help="Reanalyze existing data in save folder.",
    )
    parser.add_argument(
        "--no-reanalyze",
        "-no-reanalyze",
        "--no-reanalyse",
        "-no-reanalyse",
        "--no-reanalse",
        "-no-reanalse",
        action="store_false",
        default=None,
        dest="reanalyze",
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "--rebin_size",
        "-rebin_size",
        type=int,
        default=None,
        help="Rebinning size for grouping files before computing statistics.",
    )
    parser.add_argument(
        "--n_cores",
        "-n_cores",
        type=int,
        default=None,
        help="Number of CPU cores to use (default: from JSON, ENV N_CORES, or 1).",
    )
    
    parser.add_argument(
        "--n_boot",
        "-n_boot",
        nargs="?",
        const=-1,
        type=int,
        default=None,
        help="Number of bootstrap samples for ANALYTICAL Continuation. If provided without a value, interactive bootstrap selection is used.",
    )
    
    parser.add_argument("--ana_boot_sac", "-ana_boot_sac", action="store_true", default=None, help="Analysis of Bootstrapped SAC runs.")
    
    parser.add_argument(
        "--update_sac_params",
        "-update_sac_params",
        action="store_true",
        default=None,
        help="Whether to update the MaxEnt parameter files in the folders with analyzed data.",
    )
    parser.add_argument(
        "--plot", 
        "-plot",
        action="store_true",
        default=None,
        help="Whether to plot the SAC results and GF after analysis.")
    
    parser.add_argument(
        "--include_sac_checkpoint",
        action="store_true",
        default=False,
        help="Adds checkpoint in SAC_run scripts."
    )

    parser.add_argument(
        "--remove_sac_checkpoint",
        action="store_true",
        default=False,
        help="Remove checkpoint in SAC_run scripts."
    )

    option_alias_map = {
        "-h": "-h",
        "--h": "--h",
        "--help": "--help",
        "--maxent_parameter": "--maxent_parameter",
        "-maxent_parameter": "--maxent_parameter",
        "--maxent_binary": "--maxent_binary",
        "-maxent_binary": "--maxent_binary",
        "--sim_path": "--sim_path",
        "-sim_path": "--sim_path",
        "--save_folder": "--save_folder",
        "-save_folder": "--save_folder",
        "--sim_folder_pattern": "--sim_folder_pattern",
        "-sim_folder_pattern": "--sim_folder_pattern",
        "--file_structure": "--file_structure",
        "-file_structure": "--file_structure",
        "--general_log": "--general_log",
        "-general_log": "--general_log",
        "--nt": "--nt",
        "-nt": "--nt",
        "--reana": "--reanalyze",
        "-reana": "--reanalyze",
        "--reanalyze": "--reanalyze",
        "-reanalyze": "--reanalyze",
        "--reanalyse": "--reanalyze",
        "-reanalyse": "--reanalyze",
        "--reanalse": "--reanalyze",
        "-reanalse": "--reanalyze",
        "--no-reanalyze": "--no-reanalyze",
        "-no-reanalyze": "--no-reanalyze",
        "--no-reanalyse": "--no-reanalyze",
        "-no-reanalyse": "--no-reanalyze",
        "--no-reanalse": "--no-reanalyze",
        "-no-reanalse": "--no-reanalyze",
        "--rebin_size": "--rebin_size",
        "-rebin_size": "--rebin_size",
        "--n_cores": "--n_cores",
        "-n_cores": "--n_cores",
        "--n_boot": "--n_boot",
        "-n_boot": "--n_boot",
        "--ana_boot_sac": "--ana_boot_sac",
        "-ana_boot_sac": "--ana_boot_sac",
        "--update_sac_params": "--update_sac_params",
        "-update_sac_params": "--update_sac_params",
        "--plot": "--plot",
        "-plot": "--plot",
    }

    normalized_argv = normalize_cli_option_tokens(sys.argv[1:], option_alias_map)
    args = parser.parse_args(normalized_argv)

    sl_dir = Path(__file__).resolve().parent.parent.parent
    sim_path = pick_value(args.sim_path, default=os.getcwd())
    save_folder = pick_value(args.save_folder)
    sim_folder_pattern = pick_value(args.sim_folder_pattern, default="**")
    file_structure = pick_value(args.file_structure)
    reanalyze = bool(pick_value(args.reanalyze, default=False))

    rebin_size = coerce_int(pick_value(args.rebin_size, default=1), 1)
    if rebin_size < 1:
        rebin_size = 1

    n_cores = coerce_int(pick_value(args.n_cores, default=1), 1)
    n_tau = pick_value(args.nt)

    if args.n_boot is not None and args.n_boot != -1 and args.n_boot < 1:
        parser.error("--n_boot must be >= 1 or empty for interactive selection.")

    general_log_path = pick_value(args.general_log)
    if general_log_path:
        general_log_path = os.path.abspath(general_log_path)

    sac_params_path = pick_value(args.maxent_parameter)
    if sac_params_path:
        sac_params_path = os.path.abspath(sac_params_path)
    sac_params_file_name = os.path.basename(sac_params_path) if sac_params_path else None

    max_ent_binary = pick_value(args.maxent_binary)
    if not max_ent_binary and sl_dir:
        max_ent_binary = os.path.join(os.path.abspath(sl_dir), "build", "bin", "an_cont")
    if max_ent_binary:
        max_ent_binary = os.path.abspath(max_ent_binary)

    if sl_dir:
        sl_dir = os.path.abspath(sl_dir)
    sim_path = os.path.abspath(sim_path)
    if save_folder:
        save_folder = os.path.abspath(save_folder)
    
    


    
    return AnalysisConfig(
        sl_dir=sl_dir,
        n_cores=n_cores,
        sim_path=sim_path,
        save_folder=save_folder,
        reanalyze=reanalyze,
        sac_params_path=sac_params_path,
        sac_params_file_name=sac_params_file_name,
        max_ent_binary=max_ent_binary,
        n_tau=n_tau,
        file_structure=file_structure,
        sim_folder_pattern=sim_folder_pattern,
        rebin_size=rebin_size,
        general_log_path=general_log_path,
        update_sac_params=bool(args.update_sac_params),
        n_boot=args.n_boot,
        plot=bool(args.plot),
        ana_boot_sac=bool(args.ana_boot_sac),
        no_trace=bool(args.no_trace),
        no_trace_spin=bool(args.no_trace_spin),
        remove_sac_checkpoint=args.remove_sac_checkpoint,
        include_sac_checkpoint=args.include_sac_checkpoint,
        force_ana=args.force_ana,
        rebuild_ana_script=args.rebuild_ana_script,
        no_sac_cov=args.no_sac_cov,
    )

# if __name__=="__main__":
#     path =  "/Users/luis/Documents/_WORK/Coding/SL_ANALYSIS/SuperLattice/general_log_test.txt"
#     print(get_beta_from_general_log(path))