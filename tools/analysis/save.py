import shutil
import os
import numpy as np
from ana_tools import make_dir, pbr
import glob
import fnmatch
from pathlib import Path
import subprocess

def save_results(save_path, data_idx, theta_unbiased_real, sigma_real, cov_real, cov_imag, sign, sign_err, idx_list, n_tau, beta, config, cov_block_provider=None):
    ParameterFilePath = config.sac_params_path
    ParameterFileName = config.sac_params_file_name
    MaxEntBinary = config.max_ent_binary
    reanalyze = config.reanalyze
    superlattice_dir = config.sl_dir
    sac_cov_bool = config.no_sac_cov


    def create_max_ent_script(current_folder, parameter_file_path, parameter_file_name, max_ent_binary, data_file_path, reanalyze, sac_cov_bool, sac_cov_path, logs_dir_name="logs_an_cont"):
        """
        Erstellt ein MaxEnt-Skript für analytische Fortsetzung.
        
        Parameters
        ----------
        current_folder : str
            Der Ordner, in dem das Skript erstellt wird.
        parameter_file_path : str
            Pfad zur Parameterdatei (wird kopiert).
        parameter_file_name : str
            Name der Parameterdatei.
        max_ent_binary : str
            Pfad zum MaxEnt-Binary.
        data_file_path : str
            Pfad zur Datendatei (z. B. die gespeicherte .txt-Datei).
        logs_dir_name : str, optional
            Name des Logs-Verzeichnisses (Standard: "logs_an_cont").
            cd e
            – -AC parameters - mandatory: file name of the parameters file;
            – -logs - mandatory: directory where to place logs and results;
            – -AC input corr - mandatory: input file of the Euclidean correlator;
            – -AC subtract corr - optional: filename of the correlaotr to be subtracted from the original one (if one is interested e.g. in the difference between two spectral functions).
            – -AC checkpoint - optional: checkpoint file to start from already thermalized spectral functions (checkpoint files
        """
        # Parameterdatei kopieren
        shutil.copy(parameter_file_path, current_folder) 
        
        # Logs-Verzeichnis erstellen
        max_ent_dir = os.path.join(current_folder, logs_dir_name)
        make_dir(max_ent_dir, reanalyze=reanalyze)
        
        # Skript erstellenx
        script_path = os.path.join(current_folder, 'run_ana_cont_script.sh')
        
        if sac_cov_bool:
            with open(script_path, 'w') as f:
                f.write(f'nohup {max_ent_binary} \\\n\t -AC_parameters {os.path.join(current_folder, parameter_file_name)} \\\n\t -logs {max_ent_dir} \\\n\t -AC_input_corr {data_file_path} &\n')
        else:
            with open(script_path, 'w') as f:
                f.write(f'nohup {max_ent_binary} \\\n\t -AC_parameters {os.path.join(current_folder, parameter_file_name)} \\\n\t -logs {max_ent_dir} \\\n\t -AC_input_corr {data_file_path}\\\n\t -AC_covariance {sac_cov_path} &\n')

        # Berechtigungen setzen
        subprocess.run(["chmod","+rwx",f"{script_path}"])
        # os.system(f"chmod +rwx {script_path}")

    def overwrite_default_param_placeholders(parameter_file_path, nt, beta):
        beta_value = beta
        nt_value = nt
        with open(parameter_file_path, "r") as f:
            content = f.read()

        content = content.replace("#BETA_VALUE#", str(beta_value))
        content = content.replace("#NT#", str(nt_value))

        with open(parameter_file_path, "w") as f:
            f.write(content)
    
    if not make_dir(save_path, reanalyze):
        pbr(f"Skipping save, directory exists: {save_path}")
        return
    print(f"Saving results to: {save_path}")
    
    # Save Sign Statistics
    labels = [
        "Sign_EqTime",
        "Sign_TimeDisplaced"
    ]
    with open(os.path.join(save_path, "sign_means_and_errors.txt"), "w") as f:
        f.write(f"{'Quantity':<20} {'Mean_Re':>15} {'Mean_Im':>15} {'SEM_Re':>15} {'SEM_Im':>15}\n")
        for label, signmean, signsem in zip(labels, sign, sign_err):
            f.write(
                f"{label:<20} "
                f"{np.real(signmean):15.6e} {np.imag(signmean):15.6e} "
                f"{np.real(signsem):15.6e} {np.imag(signsem):15.6e}\n"
            )
            
    for i, Kvec in enumerate(data_idx):
        # Sicherstellen, dass wir nicht out-of-bounds lesen
        if i >= len(theta_unbiased_real): 
            break

        Data_avg_real = theta_unbiased_real[i,:]
        Data_sem_real = sigma_real[i,:]
        Index = idx_list[i]
        
        num_blocks = Data_avg_real.shape[0] // n_tau
        
        K1, K2 = Kvec
    
        for blockindex in range(num_blocks):
            # Slicing Indices
            start_idx = blockindex * n_tau
            end_idx = (blockindex + 1) * n_tau
            
            DataAtBlock_real = Data_avg_real[start_idx:end_idx]
            SemAtBlock_real = Data_sem_real[start_idx:end_idx]
            IndexAtBlock = Index[start_idx:end_idx, :]
            
            Spin0 = int(np.real(IndexAtBlock[0, 1]))
            Spin1 = int(np.real(IndexAtBlock[0, 2]))
            Orbital0 = int(np.real(IndexAtBlock[0, 3]))
            Orbital1 = int(np.real(IndexAtBlock[0, 4]))
            Timeslices = IndexAtBlock[:, 0]
            
            G_Real_Avg = DataAtBlock_real[:]
            G_Real_Avg_Err = SemAtBlock_real[:]
            
            GFName = f"K1_{K1}_K2_{K2}_S1_{Spin0}_S2_{Spin1}_L1_{Orbital0}_L2_{Orbital1}"
            

            CurrentFolder = os.path.join(save_path, GFName)
            make_dir(CurrentFolder, reanalyze)
            
            FileName_real = GFName + ".txt"
            FilePath_real = os.path.join(CurrentFolder, FileName_real)
            DataToSave_real = np.column_stack((Timeslices, G_Real_Avg, G_Real_Avg_Err))
            np.savetxt(FilePath_real, DataToSave_real, fmt="%.10f", delimiter="\t")

            obs_comp_count = theta_unbiased_real.shape[1]
            obs_start = i * obs_comp_count
            obs_end = (i + 1) * obs_comp_count
            if cov_block_provider is not None:
                global_start = obs_start + start_idx
                global_end = obs_start + end_idx
                CovAtBlock_real, CovAtBlock_imag = cov_block_provider(global_start, global_end)
            else:
                obs_cov_real = cov_real[obs_start:obs_end, obs_start:obs_end]
                obs_cov_imag = cov_imag[obs_start:obs_end, obs_start:obs_end]

                CovAtBlock_real = obs_cov_real[start_idx:end_idx, start_idx:end_idx]
                CovAtBlock_imag = obs_cov_imag[start_idx:end_idx, start_idx:end_idx]
            sac_cov_path_real = os.path.join(CurrentFolder, GFName + "_covariance_real.txt")
            np.savetxt(sac_cov_path_real, CovAtBlock_real, fmt="%.10e", delimiter="\t")
            #np.savetxt(os.path.join(CurrentFolder, GFName + "_covariance_imag.txt"), CovAtBlock_imag, fmt="%.10e", delimiter="\t")


            if ParameterFilePath == None or not os.path.isfile(ParameterFilePath): 
                cwd = Path(os.getcwd())

                if fnmatch.fnmatch(Path(save_path).name, "boot_*"):
                    obs_type = os.path.basename(os.path.dirname(save_path))
                    main_save_path = os.path.dirname(os.path.dirname(save_path))
                else:
                    obs_type = os.path.basename(save_path)
                    main_save_path = os.path.dirname(save_path)

                print(obs_type)
                ParameterFilePaths = list(cwd.glob(f"*/parameters_an_cont_{obs_type}.txt"))
                
                if len(ParameterFilePaths) > 0:
                    ParameterFilePath = str(ParameterFilePaths[0])
                    ParameterFileName = os.path.basename(ParameterFilePath)
                else:
                    sac_params_dir = os.path.join(main_save_path, ".SAC_PARAMS")
                    make_dir(sac_params_dir, False) #Never reanalyze the default folder, only create if it does not exist.
                    
                    ParameterFileName= f"parameter_an_cont_{obs_type}.txt"
                    ParameterFilePath = os.path.join(sac_params_dir, ParameterFileName)

                    if not os.path.isfile(ParameterFilePath):
                        default_param_file = os.path.join(superlattice_dir, "tools/analysis/res/parameter_an_cont_default.txt")
                        subprocess.run(["cp",f"{default_param_file}",f"{ParameterFilePath}"])

                    overwrite_default_param_placeholders(ParameterFilePath, n_tau, beta)

            
            if ParameterFilePath and ParameterFileName and MaxEntBinary:
                create_max_ent_script(
                    CurrentFolder,
                    ParameterFilePath,
                    ParameterFileName,
                    MaxEntBinary,
                    FilePath_real,
                    reanalyze,
                    sac_cov_bool,
                    sac_cov_path_real,
                )

    print("Done!\n")

def save_results_eq_time(save_path, data_idx, theta_unbiased_real, theta_unbiased_imag, sigma_real, sigma_imag, cov_real, cov_imag, sign, sign_err, reanalyze):
    if not make_dir(save_path, reanalyze):
        pbr(f"Skipping save, directory exists: {save_path}")
        return
    print(f"Saving eq_time results to: {save_path}")
    
    # Save Sign Statistics
    with open(os.path.join(save_path, "sign_means_and_errors.txt"), "w") as f:
        f.write(f"Sign_EqTime: {sign:.6e} ± {sign_err:.6e}\n")
    
    # Save form factors
    with open(os.path.join(save_path, "form_factors.txt"), "w") as f:
        f.write("k1\tk2\t\treal\t\terr_real\n")
        for i, (k1, k2) in enumerate(data_idx):
            real = theta_unbiased_real[i]
            imag = theta_unbiased_imag[i]
            err_real = sigma_real[i]
            err_imag = sigma_imag[i]
            f.write(f"{k1}\t{k2}\t\t{real:.10f}\t\t{err_real:.10f}\n") # {imag:.10f} {err_imag:.10f}\n")

    np.savetxt(os.path.join(save_path, "covariance_real.txt"), cov_real, fmt="%.10e", delimiter="\t")
    np.savetxt(os.path.join(save_path, "covariance_imag.txt"), cov_imag, fmt="%.10e", delimiter="\t")
    
    print("Done!\n")



def save_results_part_numbers(save_path, data_idx, theta_unbiased_real, theta_unbiased_imag, sigma_real, sigma_imag, cov_real, cov_imag, sign, sign_err, reanalyze):
    if not make_dir(save_path, reanalyze):
        pbr(f"Skipping save, directory exists: {save_path}")
        return
    print(f"Saving eq_time results to: {save_path}")
    
    # Save Sign Statistics
    with open(os.path.join(save_path, "sign_means_and_errors.txt"), "w") as f:
        f.write(f"Sign_EqTime: {sign:.6e} ± {sign_err:.6e}\n")
    
    # Save form factors
    with open(os.path.join(save_path, "part_numbers.txt"), "w") as f:
        f.write("sublat\tspin\t\treal\t\terr_real\n")
        for i, (sublat, spin) in enumerate(data_idx):
            real = theta_unbiased_real[i]
            imag = theta_unbiased_imag[i]
            err_real = sigma_real[i]
            err_imag = sigma_imag[i]
            f.write(f"{sublat}\t{spin}\t\t{real:.10f}\t\t{err_real:.10f}\n") # {imag:.10f} {err_imag:.10f}\n")

    np.savetxt(os.path.join(save_path, "covariance_real.txt"), cov_real, fmt="%.10e", delimiter="\t")
    np.savetxt(os.path.join(save_path, "covariance_imag.txt"), cov_imag, fmt="%.10e", delimiter="\t")
    
    print("Done!\n")
