import numpy as np
from ana_tools import pbr

def _expand_to_data_dims(values, data):
    while values.ndim < data.ndim:
        values = np.expand_dims(values, axis=-1)
    return values

def _assert_nonzero_sign(signs, context):
    if np.any(np.isclose(np.abs(signs), 0.0, atol=1e-32)):
        raise ZeroDivisionError(f"Average sign is zero during {context}; reweighting is ill-defined.")

def rebin_data(all_signs, all_data, rebin_size):
    
    sign_count_old = len(all_signs)
    data_count_old = len(all_data)
    nonzero_mask = np.array(all_signs)[:, 1] != 0.0
    all_signs = np.array(all_signs)[nonzero_mask]
    all_data = np.array(all_data)[nonzero_mask]
    sign_count = len(all_signs)
    data_count = len(all_data)
    
    if sign_count_old != sign_count:
        pbr(f"Warning: Omitted {sign_count_old - sign_count} data points with zero average sign during rebinning.")

    if sign_count != data_count:
        raise ValueError(f"Sign count ({sign_count}) does not match data count ({data_count}). Fatal error.")
    
    num_groups = sign_count // rebin_size
    if num_groups == 0:
        raise ValueError(f"Cannot rebin {len(all_signs)} data points with rebin_size {rebin_size}. Not enough data.")
    else:
        if rebin_size > 1:
            print(f"Rebinning {sign_count} data points by a factor of {rebin_size} into {num_groups} groups.")
            print(f"Omitting {len(all_signs) - num_groups * rebin_size} leftover data entries.")
        
    # Vectorized rebinning.  The data in qmc_bin_averages files are already
    # per-bin ratios <O * sign> / <sign>.  Preserve the numerator under
    # rebinning by averaging data * sign, then storing the rebinned ratio
    # data_rebinned/sign_rebinned. Then the analysis will multiply by sign again.
    
    
    
    all_signs_array = np.array(all_signs[:num_groups * rebin_size])  # shape (num_groups * rebin_size, 2) #In order to omit leftovers
    all_signs_array = all_signs_array.reshape(num_groups, rebin_size, 2)  # shape (num_groups, rebin_size, 2) #Reshape into groups
    all_signs = np.mean(all_signs_array, axis=1)  # shape (num_groups, 2); Mean over a rebin. 
    
    all_data_array = np.array(all_data[:num_groups * rebin_size])  # shape (num_groups * rebin_size, ...) #In order to omit leftovers
    all_data_array = all_data_array.reshape(num_groups, rebin_size, *all_data_array.shape[1:])  # shape (num_groups, rebin_size, ...)
    data_signs = _expand_to_data_dims(all_signs_array[:, :, 1], all_data_array)
    numerator = np.mean(all_data_array * data_signs, axis=1)
    denominator = all_signs[:, 1]
    _assert_nonzero_sign(denominator, "time-displaced rebinning")
    all_data = numerator / _expand_to_data_dims(denominator, numerator)
    return all_signs, all_data

def rebin_data_eq_time(all_signs, all_data, rebin_size):
    all_signs = np.asarray(all_signs)
    all_data = np.asarray(all_data)
    
    sign_count_old = len(all_signs)
    data_count_old = len(all_data)
    
    # In eq_time, all_signs is a 1D array of complex numbers
    nonzero_mask = all_signs != 0.0
    all_signs = all_signs[nonzero_mask]
    all_data = all_data[nonzero_mask]
    
    sign_count = len(all_signs)
    data_count = len(all_data)
    
    if sign_count_old != sign_count:
        pbr(f"Warning: Omitted {sign_count_old - sign_count} data points with zero average sign during eq_time rebinning.")

    if sign_count != data_count:
        raise ValueError(f"Sign count ({sign_count}) does not match data count ({data_count}). Fatal error.")

    num_files = len(all_signs)
    num_groups = num_files // rebin_size
    if num_groups == 0:
        raise ValueError(f"Cannot rebin {num_files} data points with rebin_size {rebin_size}. Not enough data.")
    else:
        if rebin_size > 1:
            print(f"Rebinning {num_files} data points by a factor of {rebin_size} into {num_groups} groups.")
            print(f"Omitting {num_files - num_groups * rebin_size} leftover data entries.")
    
    all_signs_array = all_signs[:num_groups * rebin_size].reshape(num_groups, rebin_size)
    all_signs = all_signs_array.mean(axis=1)
    
    # Rebin data: all_data shape (num_files, num_k).  Preserve
    # <O * sign> by reconstructing the numerator before averaging.
    all_data_array = all_data[:num_groups * rebin_size].reshape(num_groups, rebin_size, -1)
    data_signs = _expand_to_data_dims(all_signs_array, all_data_array)
    numerator = np.mean(all_data_array * data_signs, axis=1)
    _assert_nonzero_sign(all_signs, "equal-time rebinning")
    all_data = numerator / _expand_to_data_dims(all_signs, numerator)
    
    return all_signs, all_data

def jackknife_reweighting(data,signs):
    """
    Jackknife estimator for per-bin sign-normalized data.

    Each data sample is assumed to be <O * sign>_bin / <sign>_bin.  Multiplying
    by the corresponding bin sign reconstructs the numerator, and the final
    estimator is the jackknife ratio of numerator and average sign.
    """
    data = np.asarray(data)
    signs = _expand_to_data_dims(np.asarray(signs), data)

    numerator_data = data * signs
    numerator_tot = np.mean(numerator_data, axis=0)
    sign_tot = np.mean(signs, axis=0)
    _assert_nonzero_sign(sign_tot, "jackknife reweighting")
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
    m = len(data)
    if m < 2:
        raise ValueError("Need at least 2 samples for jackknife covariance.")

    data = np.asarray(data)

    # Build leave-one-out jackknife samples.
    if signs is None:
        theta_tot = np.mean(data, axis=0)

        thetak = (m * theta_tot - data) / (m - 1)
    else:
        signs = np.asarray(signs)

        signs = _expand_to_data_dims(signs, data)

        numerator_data = data * signs

        numerator_tot = np.mean(numerator_data, axis=0)
        sign_tot = np.mean(signs, axis=0)
        _assert_nonzero_sign(sign_tot, "jackknife covariance")

        nk = (m * numerator_tot - numerator_data) / (m - 1)
        sk = (m * sign_tot - signs) / (m - 1)

        while sk.ndim < nk.ndim:
            sk = np.expand_dims(sk, axis=-1)

        if np.all(sign_tot == 1.0 + 0j):
            thetak = nk
        else:
            thetak = nk / sk

    # Flatten observable dimensions, covariance is over components.
    thetak_flat = thetak.reshape(m, -1)

    thetak_real = np.real(thetak_flat)
    mean_real = np.mean(thetak_real, axis=0)
    delta_real = thetak_real - mean_real
    cov_real = (m - 1) / m * (delta_real.T @ delta_real)

    thetak_imag = np.imag(thetak_flat)
    mean_imag = np.mean(thetak_imag, axis=0)
    delta_imag = thetak_imag - mean_imag
    cov_imag = (m - 1) / m * (delta_imag.T @ delta_imag)
    
    if (
        np.isnan(np.real(cov_real)).any()
        or np.isnan(np.imag(cov_real)).any()
        or np.isnan(np.real(cov_imag)).any()
        or np.isnan(np.imag(cov_imag)).any()
    ):
        raise FloatingPointError("NaN detected in jackknife_covariance result.")
    return cov_real, cov_imag


def jackknife_covariance_block_provider(data, signs=None):
    """
    Return a function that computes covariance blocks on demand to limit memory use.
    """
    m = len(data)
    data = np.asarray(data)
    data_flat = data.reshape(m, -1)

    signs_block = None
    if signs is not None:
        signs_block = np.asarray(signs)
        while signs_block.ndim > 2 and signs_block.shape[-1] == 1:
            signs_block = np.squeeze(signs_block, axis=-1)
        if signs_block.ndim == 1:
            signs_block = signs_block[:, np.newaxis]

    def cov_block(start, end):
        data_block = data_flat[:, start:end]
        return jackknife_covariance(data_block, signs_block)

    return cov_block


def ana_bootstraped():
    print("Analysis of Bootstrapped SAC runs is not yet implemented.")
