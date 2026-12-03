# Copyright (C) 2026 [Klemen Pečnik / National Institute of Chemistry]
# SPDX-License-Identifier: GPL-3.0-or-later

import numpy as np
from spin_database import _GAMMA_MAP
from matplotlib.widgets import Cursor
import matplotlib.pyplot as plt
import json
import re

def get_spectrometer_frequencies(spectrometer_1H_MHz):
    """
    Calculates the base spectrometer frequency in Hz for all known nuclei.
    Returns frequencies in Hz for exact quantum calculations.
    """
    freq_Hz = {}
    gamma_1H = _GAMMA_MAP['H']

    # 1H base frequency in Hz (800 MHz -> 800,000,000 Hz)
    spectrometer_1H_Hz = spectrometer_1H_MHz * 1e6

    for key, gamma_nucleus in _GAMMA_MAP.items():
        # Physical Larmor base frequency (Hz) for nucleus 'key' at the magnetic field B0
        freq_Hz[key] = spectrometer_1H_Hz * (gamma_nucleus / gamma_1H)
    return freq_Hz


def ppm_to_hz(ppm_positions, nuclei_types, spectrometer_1H_MHz):
    """
    Converts chemical shifts (ppm) to true absolute Larmor frequencies (Hz).
    Returns:
        v_calculated (np.array): Absolute frequencies in Hz for the Hamiltonian.
        freq_Hz_map (dict): Base spectrometer frequencies in Hz per nucleus type.
    """
    if len(ppm_positions) != len(nuclei_types):
        raise ValueError("ppm_positions and nuclei_types must have the same length.")

    # Single source of truth for base frequencies in Hz
    freq_Hz_map = get_spectrometer_frequencies(spectrometer_1H_MHz)
    v_calculated = []
    
    for i, ppm in enumerate(ppm_positions):
        nucleus_type = nuclei_types[i]
        
        if nucleus_type not in freq_Hz_map:
            raise ValueError(f"Unknown nucleus type: {nucleus_type}. Must be one of {list(_GAMMA_MAP.keys())}")
        
        # Absolute Larmor Frequency = v0 * (1 + delta/1e6)
        base_v0_Hz = freq_Hz_map[nucleus_type]
        absolute_larmor_Hz = base_v0_Hz * (1.0 + ppm / 1e6)
        
        v_calculated.append(absolute_larmor_Hz)

    return np.array(v_calculated), freq_Hz_map


def convert_pairs_to_j_matrix(nspins, coupling_pairs, verbose=True):
    """
    Converts a list of (i, j, value) tuples into an N x N J_matrix.
    
    Args:
        nspins: Total number of spins in the system.
        coupling_pairs: List of (i, j, J_value) tuples.
        verbose: If True, prints the matrix to console for verification.
    """
    if verbose:
        print("-" * 30)
        print(">>> J-COUPLING MATRIX CONSTRUCTION <<<")

    J = np.zeros((nspins, nspins))
    
    for i, j, j_val in coupling_pairs:
        if i >= nspins or j >= nspins:
            raise IndexError(f"Coupling pair ({i}, {j}) exceeds spin count {nspins}.")
        if i == j:
            print(f"Warning: Ignoring J-coupling for atom to itself at index {i}.")
            continue
            
        # J-matrices are symmetric (J_ij = J_ji)
        J[i, j] = j_val
        J[j, i] = j_val
    
    if verbose:
        print("\nCalculated J Matrix (Hz):\n", np.array_str(J, precision=1, suppress_small=True))
        print("-" * 30)
        
    return J


def construct_transition_matrix_mz(mz_groups, states, spins):
    """
    Constructs the transition matrix by only checking pairs of states 
    that could possibly be connected (same Mz or adjacent Mz).
    """
    # Note: For NMR, observable transitions (Ix) connect Mz and Mz +/- 1
    # For now, let's keep it simple and just build the connections
    # between the states you already have.
    
    num_states = len(states)
    T = np.zeros((num_states, num_states), dtype=int)

    # We only iterate through the states we know exist
    # This prevents checking millions of irrelevant combinations
    for i in range(num_states):
        for j in range(i + 1, num_states):
            state1 = states[i]
            state2 = states[j]
            
            # The Selection Rule:
            # 1. Only one nucleus changes
            # 2. That change is +/- 1.0
            diff_count = 0
            allowed_change_magnitude = True
            
            for k in range(len(spins)):
                diff = state1[k] - state2[k]
                if diff != 0:
                    diff_count += 1
                    if not np.isclose(abs(diff), 1.0):
                        allowed_change_magnitude = False
                        break
            
            if diff_count == 1 and allowed_change_magnitude:
                T[i, j] = 1
                T[j, i] = 1  # Symmetry
                
    return T


def filter_signals_by_nucleus(signals, v, nuclei_types, target_nucleus, tolerance_hz=200.0):
    """
    Filters raw [2, N] signals (Hz, Intensity) to include only transitions within
    tolerance_hz of any Larmor center belonging to target_nucleus.

    Returns:
        filtered_signals (np.ndarray): [2, M] array of matching transitions.
        target_v_centers (np.ndarray): Larmor center frequencies (Hz) for target_nucleus.
    """
    # Indices of the target nucleus type (e.g., indices 0 and 1 for 'H')
    target_indices = [i for i, n_type in enumerate(nuclei_types) if n_type == target_nucleus]
    if not target_indices:
        raise ValueError(f"Nucleus type '{target_nucleus}' not found in system setup.")

    # Get all Larmor frequencies that belong to the target nucleus type
    target_v_centers = v[target_indices]

    # Check proximity of every raw transition to all target Larmor centers
    raw_hz = signals[0]
    is_target_signal = np.zeros(len(raw_hz), dtype=bool)
    for center_freq in target_v_centers:
        is_target_signal |= np.isclose(raw_hz, center_freq, atol=tolerance_hz, rtol=0.0)

    filtered_signals = signals[:, is_target_signal]

    if filtered_signals.shape[1] == 0:
        raise ValueError(
            f"No NMR transitions found within the {tolerance_hz} Hz tolerance band for {target_nucleus}."
        )

    return filtered_signals, target_v_centers


def combine_close_signals(filtered_raw_signals, threshold_hz=0.01):
    """
    Groups transitions closer than threshold_hz, averaging their frequencies
    and summing their intensities.

    Args:
        filtered_raw_signals (np.ndarray): [2, M] array of (Frequency_Hz, Intensity).
        threshold_hz (float): Max frequency gap (Hz) to merge adjacent transitions.

    Returns:
        np.ndarray: [K, 2] array of combined peaks with columns [Frequency_Hz, Intensity].
    """
    if filtered_raw_signals.size == 0:
        return np.empty((0, 2))

    # Sort transitions by frequency
    spectra_peaks_filt = filtered_raw_signals.T
    spectra_peaks_filt_sort = spectra_peaks_filt[spectra_peaks_filt[:, 0].argsort()].T

    # Find indices where adjacent frequencies differ by more than threshold_hz
    differences = np.abs(np.diff(spectra_peaks_filt_sort[0]))
    group_separators = np.where(differences > threshold_hz)[0] + 1
    group_separators = np.concatenate([
        np.array([0]),
        group_separators,
        np.array([len(spectra_peaks_filt_sort[0])])
    ])

    # Average frequency and sum intensity within each group
    combined_arrays = []
    for i in range(len(group_separators) - 1):
        sub_array = spectra_peaks_filt_sort[:, group_separators[i]:group_separators[i+1]]
        average_row = np.mean(sub_array[0], axis=0)
        sum_row = np.sum(sub_array[1], axis=0)
        zdruzen = np.vstack([average_row, sum_row])
        combined_arrays.append(zdruzen)

    return np.hstack(combined_arrays).T if combined_arrays else np.empty((0, 2))


def revert_frequency_shift(combined_signals, v_shifted, v_shift_hz):
    """
    Reverts the artificial frequency scaling shift applied to combined peaks
    by subtracting each peak's nucleus-specific Hz shift.

    Args:
        combined_signals (np.ndarray): [K, 2] array of [Frequency_Hz, Intensity].
        v_shifted (np.ndarray): Shifted Larmor frequencies (Hz) used in the Hamiltonian.
        v_shift_hz (np.ndarray): Hz shift applied to each nucleus (v_shifted - v_un_shifted).

    Returns:
        np.ndarray: Copy of combined_signals with frequencies restored to the un-shifted scale.
    """
    corrected_signals = combined_signals.copy()
    if corrected_signals.size == 0:
        return corrected_signals

    for i in range(corrected_signals.shape[0]):
        shifted_freq = corrected_signals[i, 0] 
        closest_nucleus_idx = np.argmin(np.abs(shifted_freq - v_shifted))
        corrected_signals[i, 0] -= v_shift_hz[closest_nucleus_idx]

    return corrected_signals


def apply_base_frequency_subtraction(combined_signals_filt, spectrometer_1H_MHz, target_nucleus, subtract_base=False):
    """
    Keeps absolute frequencies (e.g., ~800,000,000 Hz for 1H) by default (subtract_base=False), or subtracts
    the carrier base frequency for target_nucleus to return offset frequencies (Hz)
    when subtract_base=True.
    """
    display_signals = combined_signals_filt.copy()
    if subtract_base and display_signals.size > 0:
        spectrometer_freqs_Hz = get_spectrometer_frequencies(spectrometer_1H_MHz)
        base_ref_freq_Hz = spectrometer_freqs_Hz[target_nucleus]
        display_signals[:, 0] -= base_ref_freq_Hz

    return display_signals


def export_signals_to_json(signals, output_path, decimals=10):
    """
    Exports [N, 2] signals (Frequency_Hz, Intensity) to a formatted JSON snippet
    with fixed decimal precision on numeric values.

    Args:
        signals (np.ndarray): [N, 2] array with columns [Frequency_Hz, Intensity].
        output_path (str): Destination file path for the JSON output.
        decimals (int): Number of decimal places to format frequencies and intensities.
    """
    freqs = signals[:, 0]
    ints = signals[:, 1]

    data_entry = {
        "frequencies_hz": [f"{f:.{decimals}f}" for f in freqs],
        "intensities": [f"{i:.{decimals}f}" for i in ints],
    }

    json_text = json.dumps(data_entry, indent=3)
    # Strip quotes around positive and negative decimal numbers so they remain valid JSON floats
    json_text_unquoted = re.sub(r'"(-?\d+\.\d+)"', r"\1", json_text)

    with open(output_path, "w", encoding="utf-8") as json_file:
        json_file.write(json_text_unquoted + ",\n")


# --- PLOTTING---

def plot_nmr_spectrum(data_to_plot_T, treshold_hz, cutoff, plot_nucleus, plot_combined, spectrometer_freqs_Hz):
    """
    Plots the NMR spectrum for the filtered nucleus with dynamic x-axis limits.
    """
    # --- LOCAL ONPICK FUNCTION DEFINITION---
    # Defined here to access 'data_to_plot_T' (which holds Hz and Intensity data)
    def onpick(event1):
        """
        Display the picked point's coordinates (ppm, Hz, Intensity) in the console.
        """
        thisline = event1.artist
        # xdata is ppm_skala (ppm)
        xdata = thisline.get_xdata() 
        ydata = thisline.get_ydata() # ydata is Intensity
        ind = event1.ind
        
        # Look up the original Hz value using the index 'ind' from the data array.
        # data_to_plot_T[:, 0] holds the Hz values.
        # 'ind' is an array of indices, typically containing one element for a single pick.
        hz_value = data_to_plot_T[ind, 0][0]
        
        ppm_value = xdata[ind][0]
        intensity_value = ydata[ind][0]
        index_value = ind[0]
        
        # Display the required output format: (ppm, Hz, intensity, index)
        print(f'onpick points (ppm, Hz, intensity, index): ({ppm_value:.4f}, {hz_value:.2f}, {intensity_value:.4f}, {index_value})')
           
    # --- END LOCAL ONPICK FUNCTION DEFINITION ---

    if plot_nucleus not in spectrometer_freqs_Hz:
        print(f"Error: Nucleus '{plot_nucleus}' not configured for plotting scale.")
        return

    ref_freq_Hz = spectrometer_freqs_Hz[plot_nucleus]
    
    # Calculate Chemical Shift ppm from absolute Hz:
    # delta (ppm) = (v - v0) / v0 * 1e6
    ppm_skala = ((data_to_plot_T[:, 0] - ref_freq_Hz) / ref_freq_Hz) * 1e6
    intensities = data_to_plot_T[:, 1]

    cm = 1 / 2.54
    fig, ax = plt.subplots(figsize=(16 * cm, 10 * cm))

    # Use stem plot for discrete spectrum lines
    markerline, stemlines, baseline = ax.stem(ppm_skala, intensities, linefmt='k-', markerfmt='ko', basefmt='k-')

    # Styles
    plt.setp(markerline, picker=5, color='k', markersize=2)
    plt.setp(stemlines, linewidth=1, color='k')
    plt.setp(baseline, linewidth=1, color='k')
    
    baseline.set_xdata([0, 1])
    baseline.set_transform(ax.get_yaxis_transform())

    # --- DYNAMIC X-AXIS LIMITS ---
    if len(ppm_skala) > 0:
        min_ppm = np.min(ppm_skala)
        max_ppm = np.max(ppm_skala)
        
        # Add 1 ppm buffer and invert the axis for NMR display
        x_min_limit = min_ppm - 1.0
        x_max_limit = max_ppm + 1.0
        
        # Set limits as (highest ppm, lowest ppm) to achieve inversion
        ax.set_xlim(x_max_limit, x_min_limit)
        
        print(f"Plotting range set from {x_min_limit:.2f} ppm to {x_max_limit:.2f} ppm.")
    else:
        ax.set_xlim(10, 0) # Default range if no signals found
        
    # Annotations and Interactivity
    title_mode = "Combined" if plot_combined else "Raw Transitions"
    title_params = f"Treshold: {treshold_hz} Hz" if plot_combined else f"Cutoff: {cutoff}"
    
    plt.title(f'Simulated NMR Spectrum ({plot_nucleus} Scale) - {title_mode} ({title_params})')
    plt.xlabel(fr'Chemical Shift $\delta$ ({plot_nucleus} ppm)')
    plt.ylabel('Relative Intensity')

    # Optional: Display the corresponding frequency scale on a second axis
    ax2 = ax.secondary_xaxis('top', functions=(lambda p: p * ref_freq_Hz, lambda h: h / ref_freq_Hz))
    ax2.set_xlabel('Frequency (Hz)')

    fig.canvas.mpl_connect('pick_event', onpick)

    # CURSOR STYLE (Crosshair)
    cursor_ref = Cursor(ax, useblit=True, color='k', linewidth=1)

    plt.tight_layout()
    plt.show(block=False)