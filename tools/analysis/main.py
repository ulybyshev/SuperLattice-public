import numpy as np
from pathlib import Path
import os
import sys
import re
from ana_tools import find_sim_run_dir, detect_patterns, get_num_lines, find_general_log, observable_name_from_pattern, update_sac_params, update_sac_scripts, trace_spgf, trace_spgf_no_spin, create_bootstrap_samples, plot_sac_and_gf, rebuild_ana_scripts
from read_in import  read_files_parallel
from stat_mod import jackknife_reweighting, jackknife_resampling, jackknife_covariance, jackknife_covariance_block_provider, rebin_data, rebin_data_eq_time, ana_bootstraped

from save import save_results, save_results_eq_time, save_results_eq_time, save_results_part_numbers
from args_parser import parse_args_error_wrapped, get_nt_from_general_log, get_beta_from_general_log
from check_sims import check_sims


def _natural_path_key(path):
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", str(path))]


def _sorted_files(paths):
    return sorted(paths, key=_natural_path_key)


def _collect_td_observables(patterns):
    td_obs = []
    for pattern in patterns:
        if "eq_time" in pattern:
            continue
        obs_name = observable_name_from_pattern(pattern)
        if obs_name not in td_obs:
            td_obs.append(obs_name)
    return td_obs


def _parse_bootstrap_input(raw_text, max_index):
    pairs = re.findall(r"(\d+)\s*,\s*(\d+)", raw_text)
    if not pairs:
        return None

    parsed = {}
    for idx_str, n_boot_str in pairs:
        idx = int(idx_str)
        n_boot = int(n_boot_str)
        if idx < 1 or idx > max_index or n_boot < 1:
            return None
        parsed[idx] = n_boot
    return parsed


def _prompt_bootstrap_plan(td_observables):
    if not td_observables:
        return {}

    while True:
        choice = input("Do you want to do bootstrapping for all td observables? (y/n): ").strip().lower()

        if choice in ("y", "yes", "YES", "Y", "Yes"):
            while True:
                n_boot_input = input("Provide n_boot: ").strip()
                try:
                    n_boot_value = int(n_boot_input)
                    if n_boot_value >= 1:
                        return {obs: n_boot_value for obs in td_observables}
                except ValueError:
                    pass
                print("Invalid n_boot. Please enter an integer >= 1.")

        elif choice in ("n", "no", "No", "NO","N"):
            print("Which observables do you want to do bootstrapping for?")
            for idx, obs in enumerate(td_observables, start=1):
                print(f"  {idx}: {obs}")

            while True:
                raw = input("Enter as idx,n_boot; idx,n_boot; ... : ").strip()
                parsed = _parse_bootstrap_input(raw, len(td_observables))
                if parsed is not None:
                    return {td_observables[idx - 1]: n_boot for idx, n_boot in parsed.items()}

                retry = input("Could not parse your input. Try again? (y/n): ").strip().lower()
                if retry not in ("y", "yes"):
                    return {}
        else:
            print("Please answer with y or n.")


def _build_bootstrap_plan(config, patterns):
    if config.n_boot is None:
        return {}

    td_observables = _collect_td_observables(patterns)
    if not td_observables:
        return {}

    if config.n_boot == -1:
        return _prompt_bootstrap_plan(td_observables)

    return {obs: config.n_boot for obs in td_observables}


def main_time_displaced(config, files, save_path, n_tau, beta, n_boot_for_observable=None):
    n_cores = config.n_cores
    rebin_size = config.rebin_size
    data_idx = None
    try:
        line_count = get_num_lines(files[0])
    except IndexError:
        sys.exit("Could not read first file to determine line count.")

    all_signs, idx_list, all_data, data_idx = read_files_parallel(files, n_cores, line_count=line_count, equal_time=0)
    print("Rebin_size",rebin_size)
    all_signs, all_data = rebin_data(all_signs, all_data, rebin_size)

    obs_name = Path(save_path).name
    if not config.no_trace and obs_name == "1el":
        if not config.no_trace_spin:
            all_data = trace_spgf(all_data, n_tau)
        else:
            all_data = trace_spgf_no_spin(all_data, n_tau)
        
    if not n_boot_for_observable:
        theta_unbiased_real, theta_unbiased_imag, sigma_real, sigma_imag = jackknife_reweighting(all_data,all_signs[:,1,np.newaxis])
        cov_block_provider = jackknife_covariance_block_provider(all_data, all_signs[:,1,np.newaxis])
        sign_real, sign_imag, sign_err_real, sign_err_imag = jackknife_resampling(all_signs)
        sign = sign_real + 1j * sign_imag
        sign_err = sign_err_real + 1j * sign_err_imag

        save_results(
            save_path,
            data_idx,
            theta_unbiased_real,
            sigma_real,
            None,
            None,
            sign,
            sign_err,
            idx_list,
            n_tau,
            beta,
            config,
            cov_block_provider=cov_block_provider
        )
    else:
        #Create bootstrapped samples from rebinned data for reweighting analysis with n_boot samples.
        bootstrapped_data = create_bootstrap_samples(all_signs, all_data, n_boot=n_boot_for_observable)
        
        for i, (boot_signs, boot_data) in enumerate(bootstrapped_data):
            theta_unbiased_real, theta_unbiased_imag, sigma_real, sigma_imag = jackknife_reweighting(boot_data,boot_signs[:,1,np.newaxis])
            cov_block_provider = jackknife_covariance_block_provider(boot_data, boot_signs[:,1,np.newaxis])
            sign_real, sign_imag, sign_err_real, sign_err_imag = jackknife_resampling(boot_signs)
            sign = sign_real + 1j * sign_imag
            sign_err = sign_err_real + 1j * sign_err_imag
            print(f"Saving bootstrap sample {i+1}/{n_boot_for_observable}... to {save_path}/boot_{i+1}")
            save_path_boot = os.path.join(save_path, f"boot_{i+1}")
            save_results(
                save_path_boot,
                data_idx,
                theta_unbiased_real,
                sigma_real,
                None,
                None,
                sign,
                sign_err,
                idx_list,
                n_tau,
                beta,
                config,
                cov_block_provider=cov_block_provider,
            )
        
def main_eq_time(config, files, save_path):
    n_cores = config.n_cores
    rebin_size = config.rebin_size
    reanalyze = config.reanalyze
    all_signs, all_k_indices, all_data, _ = read_files_parallel(files, n_cores, equal_time=1)
    
    if not all_k_indices:
        sys.exit("No valid files found for eq_time analysis.")
    
    # Assume all files have the same k_indices
    data_idx = all_k_indices[0]
    num_k = len(data_idx)
    
    # Convert to arrays
    all_data = np.array(all_data)  # shape (num_files, num_k)
    all_signs = np.array(all_signs)  # shape (num_files,)
    # Rebin
    all_signs, all_data = rebin_data_eq_time(all_signs, all_data, rebin_size)

    
    # Jackknife resampling for eq_time.
    theta_unbiased_real, theta_unbiased_imag, sigma_real, sigma_imag = jackknife_reweighting(all_data,all_signs)
    cov_real, cov_imag = jackknife_covariance(all_data, all_signs)
    
    # For signs
    sign_real, sign_imag, sign_err_real, sign_err_imag = jackknife_resampling(all_signs)
    sign = sign_real + 1j * sign_imag
    sign_err = sign_err_real + 1j * sign_err_imag
    
    save_results_eq_time(
        save_path,
        data_idx,
        theta_unbiased_real,
        theta_unbiased_imag,
        sigma_real,
        sigma_imag,
        cov_real,
        cov_imag,
        sign,
        sign_err,
        reanalyze,
    )


def main_part_numbers(config, files, save_path):
    n_cores = config.n_cores
    rebin_size = config.rebin_size
    reanalyze = config.reanalyze
    all_signs, all_sublat_spin, all_data, _ = read_files_parallel(files, n_cores, equal_time=-1)
    
    if not all_sublat_spin:
        sys.exit("No valid files found for eq_time analysis.")
    
    # Assume all files have the same sublat_spin
    data_idx = all_sublat_spin[0]
    num_k = len(data_idx)
    
    # Convert to arrays
    all_data = np.array(all_data)  # shape (num_files, num_k)
    all_signs = np.array(all_signs)  # shape (num_files,)
    # Rebin
    all_signs, all_data = rebin_data_eq_time(all_signs, all_data, rebin_size)

    
    # Jackknife resampling for eq_time.
    theta_unbiased_real, theta_unbiased_imag, sigma_real, sigma_imag = jackknife_reweighting(all_data,all_signs)
    cov_real, cov_imag = jackknife_covariance(all_data, all_signs)
    
    # For signs
    sign_real, sign_imag, sign_err_real, sign_err_imag = jackknife_resampling(all_signs)
    sign = sign_real + 1j * sign_imag
    sign_err = sign_err_real + 1j * sign_err_imag
    
    save_results_part_numbers(
        save_path,
        data_idx,
        theta_unbiased_real,
        theta_unbiased_imag,
        sigma_real,
        sigma_imag,
        cov_real,
        cov_imag,
        sign,
        sign_err,
        reanalyze,
    )
   

if __name__ == '__main__':
    config = parse_args_error_wrapped()

    if config.plot:
        plot_sac_and_gf()
        sys.exit(0)

    if config.include_sac_checkpoint or config.remove_sac_checkpoint:
        if config.include_sac_checkpoint and config.remove_sac_checkpoint:
            sys.exit("Cannot use --include_sac_checkpoint and --remove_sac_checkpoint together.")

        update_sac_scripts(config.sim_path, include=config.include_sac_checkpoint)
        sys.exit(0)

    if config.rebuild_ana_script:
        general_log_path = config.general_log_path

        if general_log_path and not os.path.isfile(general_log_path):
            print(f"Warning: configured general_log does not exist: {general_log_path}. Falling back to auto-detection.")
            general_log_path = None

        if general_log_path is None:
            run_dir = find_sim_run_dir(config.sim_path, config.sim_folder_pattern)
            general_log_path = find_general_log(run_dir)

        n_tau = config.n_tau
        if n_tau is None and general_log_path:
            n_tau = get_nt_from_general_log(general_log_path)

        beta = None
        if general_log_path:
            beta = get_beta_from_general_log(general_log_path)

        rebuild_ana_scripts(
            sim_path=config.sim_path,
            max_ent_binary=config.max_ent_binary,
            sac_params_path=config.sac_params_path,
            sl_dir=config.sl_dir,
            n_tau=n_tau,
            beta=beta,
            reanalyze=config.reanalyze,
        )
        sys.exit(0)
        
    if not config.ana_boot_sac: ##ANALYSIS OF BOOTSTRAPPED SAC RUNS.
        if not config.update_sac_params:
            sim_path = config.sim_path
            base_dir = Path(sim_path)

            run_dir = find_sim_run_dir(sim_path, config.sim_folder_pattern)
            general_log_path = config.general_log_path
            
            
            if general_log_path and not os.path.isfile(general_log_path):
                print(f"Warning: configured general_log does not exist: {general_log_path}. Falling back to auto-detection.")
                general_log_path = None

            if general_log_path is None:
                general_log_path = find_general_log(run_dir)

            if general_log_path is None:
                print("Warning: no general_log found. Continuing without general_log-derived values.")

            n_tau = config.n_tau
            if n_tau is None and general_log_path:
                n_tau = get_nt_from_general_log(general_log_path)

            beta = None
            if general_log_path:
                beta = get_beta_from_general_log(general_log_path)

            #CHECK SIMULATIONS FOR NUMERICAL INSTABILITIES BEFORE STARTING ANALYSIS.
            if not config.force_ana:
                check_sims(general_log_path)
            
            base_save_root = config.save_folder or os.path.join(sim_path, "ANALYSIS")

            if not config.file_structure:
                patterns = detect_patterns(sim_path, config.sim_folder_pattern, run_dir=run_dir)
                print(f"Detected patterns: {patterns}")
            else:
                patterns = [config.file_structure]

            bootstrap_plan = _build_bootstrap_plan(config, patterns)

            for pattern in patterns:
                print(f"\nProcessing pattern: {pattern}")
                obs_name = observable_name_from_pattern(pattern)
                save_path = os.path.join(base_save_root, obs_name)
                files = _sorted_files(list(base_dir.glob(pattern)))
                if "eq_time" in pattern:
                    main_eq_time(config, files, save_path)
                elif "part_numbers" in pattern:
                    main_part_numbers(config, files, save_path)
                else:
                    n_boot_for_observable = bootstrap_plan.get(obs_name)
                    main_time_displaced(config, files, save_path, n_tau, beta, n_boot_for_observable=n_boot_for_observable)
        else:
            print("Update SAC Params flag is set. No analysis will be performed, but SAC parameter files will be updated in existing analysis folders if needed.")
            update_sac_params(config.sim_path)
    else:
        print("Analysis of Bootstrapped SAC runs.")
        ana_bootstraped()




#TODO: Implement bootstrapping of data.
#TODO: Implement ANALYSIS of bootstrapped SAC runs.







#TODO: IMAGINARY PART -> Issue, that only real part is saved right now.
#TODO: Add equal time analysis for part number and eq_time_ed_obs
