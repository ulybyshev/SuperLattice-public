import numpy as np

def rebin_data(all_signs, all_data, rebin_size):
    sign_count = len(all_signs)
    data_count = len(all_data)
    
    if sign_count != data_count:
        raise ValueError(f"Sign count ({sign_count}) does not match data count ({data_count}). Fatal error.")
    
    num_groups = sign_count // rebin_size
    if num_groups == 0:
        raise ValueError(f"Cannot rebin {len(all_signs)} data points with rebin_size {rebin_size}. Not enough data.")
    else:
        if rebin_size > 1:
            print(f"Rebinning {sign_count} data points by a factor of {rebin_size} into {num_groups} groups.")
            print(f"Omitting {len(all_signs) - num_groups * rebin_size} leftover data entries.")
        
    # Vectorized rebinning
    all_signs_array = np.array(all_signs[:num_groups * rebin_size])  # shape (num_groups * rebin_size, 2) #In order to omit leftovers
    all_signs_array = all_signs_array.reshape(num_groups, rebin_size, 2)  # shape (num_groups, rebin_size, 2) #Reshape into groups
    all_signs = np.mean(all_signs_array, axis=1)  # shape (num_groups, 2); Mean over a rebin. 
    
    all_data_array = np.array(all_data[:num_groups * rebin_size])  # shape (num_groups * rebin_size, ...) #In order to omit leftovers
    all_data_array = all_data_array.reshape(num_groups, rebin_size, *all_data_array.shape[1:])  # shape (num_groups, rebin_size, ...)
    all_data = np.mean(all_data_array, axis=1)  # shape (num_groups, ...); Mean over a rebin.
    return all_signs, all_data

def rebin_data_eq_time(all_signs, all_data, rebin_size):
    num_files = len(all_signs)
    num_groups = num_files // rebin_size
    if num_groups == 0:
        raise ValueError(f"Cannot rebin {num_files} data points with rebin_size {rebin_size}. Not enough data.")
    else:
        if rebin_size > 1:
            print(f"Rebinning {num_files} data points by a factor of {rebin_size} into {num_groups} groups.")
            print(f"Omitting {num_files - num_groups * rebin_size} leftover data entries.")
    
    # Rebin signs
    all_signs = all_signs[:num_groups * rebin_size].reshape(num_groups, rebin_size).mean(axis=1)
    
    # Rebin data: all_data shape (num_files, num_k)
    all_data = all_data[:num_groups * rebin_size].reshape(num_groups, rebin_size, -1).mean(axis=1)
    
    return all_signs, all_data

def jackknife_reweighting(data,signs):
    while signs.ndim < data.ndim:
        signs = np.expand_dims(signs, axis=-1)

    numerator_data = data * signs
    numerator_tot = np.mean(numerator_data, axis=0)
    sign_tot = np.mean(signs, axis=0)
    theta_tot = numerator_tot / sign_tot
    m = len(data)

    nk = (m * numerator_tot - numerator_data) / (m - 1)
    sk = (m * sign_tot - signs) / (m - 1)
    

    while sk.ndim < nk.ndim:
        sk = np.expand_dims(sk, axis=-1)

    thetak = nk/sk

    theta_jack = np.mean(thetak, axis=0)
    theta_unbiased = theta_tot * m - (m-1)*theta_jack
    
    # Separate real and imaginary parts
    theta_unbiased_real = np.real(theta_unbiased)
    theta_unbiased_imag = np.imag(theta_unbiased)
    
    sigma_real = np.sqrt((m - 1) / m * np.sum((np.real(thetak) - np.real(theta_jack)) ** 2, axis=0))
    sigma_imag = np.sqrt((m - 1) / m * np.sum((np.imag(thetak) - np.imag(theta_jack)) ** 2, axis=0))
    return theta_unbiased_real, theta_unbiased_imag, sigma_real, sigma_imag

def jackknife_resampling(data):
    theta_tot = np.mean(data, axis=0)
    m = len(data)
    thetak = (m * theta_tot - data) / (m - 1)
    
    theta_jack = np.mean(thetak, axis=0)
    theta_unbiased = theta_tot * m - (m-1)*theta_jack
    
    sigma = np.sqrt((m - 1) / m * np.sum((thetak - theta_jack) ** 2, axis=0))
    
    # Separate real and imaginary parts
    theta_unbiased_real = np.real(theta_unbiased)
    theta_unbiased_imag = np.imag(theta_unbiased)
    sigma_real = np.sqrt((m - 1) / m * np.sum((np.real(thetak) - np.real(theta_jack)) ** 2, axis=0))
    sigma_imag = np.sqrt((m - 1) / m * np.sum((np.imag(thetak) - np.imag(theta_jack)) ** 2, axis=0))
    
    return theta_unbiased_real, theta_unbiased_imag, sigma_real, sigma_imag

def jackknife_covariance(data, signs=None):
    def _contains_nan(value):
        arr = np.asarray(value)
        return np.isnan(np.real(arr)).any() or np.isnan(np.imag(arr)).any()

    def _print_var(name, value):
        if isinstance(value, np.ndarray):
            print(f"{name}: shape={value.shape}, dtype={value.dtype}")
            with np.printoptions(threshold=np.inf):
                print(value)
        else:
            print(f"{name}: type={type(value)}")
            print(value)

    def _debug_and_raise(stage, debug_vars):
        print("\n=== jackknife_covariance NaN debug dump ===")
        print(f"stage: {stage}")
        print(f"m: {m}")
        for var_name, var_value in debug_vars.items():
            _print_var(var_name, var_value)
        raise FloatingPointError(f"NaN detected in jackknife_covariance at stage '{stage}'.")

    m = len(data)
    if m < 2:
        raise ValueError("Need at least 2 samples for jackknife covariance.")

    data = np.asarray(data)
    if _contains_nan(data):
        _debug_and_raise("input_data", {"data": data})

    # Build leave-one-out jackknife samples.
    if signs is None:
        theta_tot = np.mean(data, axis=0)
        if _contains_nan(theta_tot):
            _debug_and_raise("theta_tot", {"data": data, "theta_tot": theta_tot})

        thetak = (m * theta_tot - data) / (m - 1)
        if _contains_nan(thetak):
            _debug_and_raise("thetak_no_signs", {"data": data, "theta_tot": theta_tot, "thetak": thetak})
    else:
        signs = np.asarray(signs)
        if _contains_nan(signs):
            _debug_and_raise("input_signs", {"data": data, "signs": signs})

        while signs.ndim < data.ndim:
            signs = np.expand_dims(signs, axis=-1)

        numerator_data = data * signs
        if _contains_nan(numerator_data):
            _debug_and_raise("numerator_data", {"data": data, "signs": signs, "numerator_data": numerator_data})

        numerator_tot = np.mean(numerator_data, axis=0)
        sign_tot = np.mean(signs, axis=0)
        if _contains_nan(numerator_tot) or _contains_nan(sign_tot):
            _debug_and_raise(
                "totals",
                {
                    "data": data,
                    "signs": signs,
                    "numerator_data": numerator_data,
                    "numerator_tot": numerator_tot,
                    "sign_tot": sign_tot,
                },
            )

        nk = (m * numerator_tot - numerator_data) / (m - 1)
        sk = (m * sign_tot - signs) / (m - 1)
        if _contains_nan(nk) or _contains_nan(sk):
            _debug_and_raise(
                "nk_or_sk",
                {
                    "data": data,
                    "signs": signs,
                    "numerator_data": numerator_data,
                    "numerator_tot": numerator_tot,
                    "sign_tot": sign_tot,
                    "nk": nk,
                    "sk": sk,
                },
            )

        while sk.ndim < nk.ndim:
            sk = np.expand_dims(sk, axis=-1)
        if _contains_nan(sk):
            _debug_and_raise(
                "expanded_sk",
                {
                    "data": data,
                    "signs": signs,
                    "numerator_tot": numerator_tot,
                    "sign_tot": sign_tot,
                    "nk": nk,
                    "sk": sk,
                },
            )

        if np.all(sign_tot == 1.0 + 0j):
            thetak = nk
        else:
            thetak = nk / sk
        if _contains_nan(thetak):
            _debug_and_raise(
                "thetak_with_signs",
                {
                    "data": data,
                    "signs": signs,
                    "numerator_tot": numerator_tot,
                    "sign_tot": sign_tot,
                    "nk": nk,
                    "sk": sk,
                    "thetak": thetak,
                },
            )

    # Flatten observable dimensions, covariance is over components.
    thetak_flat = thetak.reshape(m, -1)
    if _contains_nan(thetak_flat):
        _debug_and_raise("thetak_flat", {"thetak": thetak, "thetak_flat": thetak_flat})

    thetak_real = np.real(thetak_flat)
    mean_real = np.mean(thetak_real, axis=0)
    delta_real = thetak_real - mean_real
    cov_real = (m - 1) / m * (delta_real.T @ delta_real)
    if _contains_nan(thetak_real) or _contains_nan(mean_real) or _contains_nan(delta_real) or _contains_nan(cov_real):
        _debug_and_raise(
            "real_covariance",
            {
                "thetak_flat": thetak_flat,
                "thetak_real": thetak_real,
                "mean_real": mean_real,
                "delta_real": delta_real,
                "cov_real": cov_real,
            },
        )

    thetak_imag = np.imag(thetak_flat)
    mean_imag = np.mean(thetak_imag, axis=0)
    delta_imag = thetak_imag - mean_imag
    cov_imag = (m - 1) / m * (delta_imag.T @ delta_imag)
    if _contains_nan(thetak_imag) or _contains_nan(mean_imag) or _contains_nan(delta_imag) or _contains_nan(cov_imag):
        _debug_and_raise(
            "imag_covariance",
            {
                "thetak_flat": thetak_flat,
                "thetak_imag": thetak_imag,
                "mean_imag": mean_imag,
                "delta_imag": delta_imag,
                "cov_imag": cov_imag,
            },
        )
    return cov_real, cov_imag


#TODO: CRITICAL; Data should not be multiplied by sign! In covariance and in reweighting!
#TODO: Adjust QMC, so that it does not devide by average sign, but rather only gives multiplied one!



def ana_bootstraped():
    print("Analysis of Bootstrapped SAC runs is not yet implemented.")