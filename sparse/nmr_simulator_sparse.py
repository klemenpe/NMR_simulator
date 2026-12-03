# NMR SIMULATOR SPARSE
# ---------------------------------------------------------------------------------------------------------------------#
# Copyright (C) 2026 [Klemen Pečnik / National Institute of Chemistry]
# SPDX-License-Identifier: GPL-3.0-or-later
#
# ---------------------------------------------------------------------------------------------------------------------#
import os
import functions
import matplotlib as mpl
from transition_state_solver import calculate_transition_states_direct_blocks
import numpy as np
import matplotlib.pyplot as plt
import time


mpl.rcParams['pdf.fonttype'] = 42 # za pdf matplotlib
plt.rcParams.update({'font.size': 8}) # fontsize za matplotlib

__version__ = "1.3.0" 

# start program execution time
start_time = time.time()

# =====================================================================================================================#
#                         <<< S I M U L A T I O N   P A R A M E T E R S >>>
# =====================================================================================================================#

# 1. SPECTROMETER AND PLOTTING SETUP
spectrometer_1H_MHz = 600  # Spectrometer frequency (in MHz for 1H)
SUBTRACT_BASE_FREQUENCY = False  # Set to True to display offset frequencies (Hz), or False for absolute frequencies (~8e8 Hz)

# Plotting settings
PLOT_NUCLEUS = 'H'             # Nucleus whose spectrum is displayed ('H', 'D', '13C', '19F', '31P', '29Si')
PLOT_COMBINED_SIGNALS = True   # If True, closely spaced transitions are grouped into one peak inside plot. Else False
tolerance_Hz = 200.0            # Max deviation (in Hz) from Larmor frequency to include a transition in the spectrum

# 3. TRANSITION FILTERING
cutoff = 0.001    # Intensity cutoff for raw transitions (lower value shows more peaks)
threshold_hz = 0.01  # Threshold (in Hz) for combining peaks if PLOT_COMBINED_SIGNALS is True they are also plotted

# 2. NUMERICAL STABILIZATION SETTINGS
# To prevent numerical artifacts when shifts are near 0 ppm, we apply a temporary uniform shift.
# This trick stabilizes the Full Hamiltonian calculation without changing the physics of the coupling.
FREQUENCY_SCALING_MODE = False  # True
SCALING_SHIFT_PPM = 1  # Artificially shift all signals by 1 ppm for calculation stability. The results will be shifted back by -1 ppm before plotting.

# JSON EXPORT SETTINGS
SAVE_JSON_OUTPUT = False # Set to True to export calculated transitions to a JSON file, or False to skip
JSON_DECIMALS = 10 # Number of decimal places to keep for exported frequencies and intensities
OUTPUT_JSON_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "simulation_results.json")  # Saves in the 'sparse' folder by default, or replace with a custom path (e.g., r"C:\folder\results.json")


# 3. MOLECULAR SETUP (H-H-D system)
# Define all nuclei in the spin system
spins = np.array([1/2, 1, 1])
nuclei_types = ['H', 'D', 'D']

# Chemical shifts (in ppm) corresponding to the nuclei defined above
# H1 at 2.50 ppm, H2 at 1.0 ppm, D at 2.50 ppm
ppm_positions = [2.50, 2.50, 2.50]

# --- J-COUPLINGS DEFINITION (Hz) ---
# Format: (Index i, Index j, J_value)
# Indices correspond to the order in the 'nuclei_types' list (0=H1, 1=D1, 2=D2)
J_COUPLING_PAIRS = [
    (0, 1, 2.0),  # J_H1D1
    (0, 2, 2.0),  # J_H1D2
    (1, 2, 0.0)   # J_D1D2
]  

# example 2: 1,4-dioxane AA'BB'X spin system (uncomment if you want to use)

#spins = np.array([0.5, 0.5, 0.5, 0.5, 0.5])
#nuclei_types = ['13C', 'H', 'H', 'H', 'H', ]
#ppm_positions = [60, 3.35, 3.35, 3.35, 3.35]
#
#J_COUPLING_PAIRS = [
#    (0, 1, 141.6),  # 13C <-> Ha,
#    (0, 2, 141.6),  # 13C <-> Hb,
#    (0, 3, 4),  # 13C <-> Hc,
#    (0, 4, 1),  # 13C <-> Hd,
#    (1, 2, -14),  # Ha <-> Hb,
#    (1, 3, 2.7),  # Ha <-> Hc,
#    (1, 4, 6.2),  # Ha <-> Hd,
#    (2, 3, 6.2),  # Hb <-> Hc,
#    (2, 4, 2.7),  # Hb <-> Hd,
#    (3, 4, -14),  # Hc <-> Hd,
#]


# =====================================================================================================================#

# 1. PREPARE PPM INPUTS and TRACK SHIFTS
# ----------------------------------------------------------#
initial_ppm_positions = np.array(ppm_positions)
shift_ppm_value = SCALING_SHIFT_PPM if FREQUENCY_SCALING_MODE else 0
scaled_ppm_positions = initial_ppm_positions + shift_ppm_value

print(f"PPM Positions Original: {initial_ppm_positions}")
print(f"PPM Positions Shifted for Calculation: {scaled_ppm_positions}")

v_un_shifted, freq_MHz_map = functions.ppm_to_hz(initial_ppm_positions, nuclei_types, spectrometer_1H_MHz)
v, _ = functions.ppm_to_hz(scaled_ppm_positions, nuclei_types, spectrometer_1H_MHz)  # v for Hamiltonian

# Calculate the precise Hz shift applied to each Larmor frequency
v_shift_hz = v - v_un_shifted 
print(f"Un-shifted Larmor Frequencies (v_un_shifted, Hz): {v_un_shifted}")
print(f"Calculated Larmor Frequencies for Hamiltonian (v, Hz): {v}")
print(f"Hz Shift Applied to Each Nucleus (v_shift_hz): {v_shift_hz}")
print("-" * 30)

# ---------------------------------------------------------------------------------------------------------------------#
#                            <<< M A I N  P R O G R A M  E X E C U T I O N >>>
# ---------------------------------------------------------------------------------------------------------------------#

# --- J MATRIX CONSTRUCTION ---
# ----------------------------------------------------------#

# 1. Build J matrix (Symmetric N x N matrix)
J_matrix = functions.convert_pairs_to_j_matrix(len(spins), J_COUPLING_PAIRS, verbose=True)


# --- MAIN QUNATUM CALCULATINS (Hamiltonian, transition matrix, transition calculation) ---
# ----------------------------------------------------------#
# 2. Directly solve transitions block-by-block (no global matrix is built) and calculate final signals
spectra_peaks = calculate_transition_states_direct_blocks(spins, v, J_matrix, cutoff=cutoff)

# 3. Print results preview
print("\nCalculated Signals (Frequency Hz, Intensity):")
num_peaks = spectra_peaks.shape[1]

# Sort transitions by frequency for clean, professional console outputs
sorted_indices = np.argsort(spectra_peaks[0])
sorted_signals = spectra_peaks[:, sorted_indices]
for idx in range(min(25, num_peaks)):
    freq = sorted_signals[0, idx]
    intensity = sorted_signals[1, idx]
    print(f"Transition {idx+1:02d}: Freq = {freq:8.4f} Hz | Intensity = {intensity:6.4f}")
    
if num_peaks > 25:
    print(f"... and {num_peaks - 20} more transitions.")


# ---------------------------------------------------------------------------------------------------------------------#
#                            <<< P O S T  P R O C E S S I N G >>>
# ---------------------------------------------------------------------------------------------------------------------#

# --- SIGNAL FILTERING BASED ON PLOT_NUCLEUS ---
# ---------------------------------------------------------------------------------------------------------------------#

spectrometer_freqs_MHz = functions.get_spectrometer_frequencies(spectrometer_1H_MHz)

# 1. Filter transitions for the target PLOT_NUCLEUS
try:
    filtered_raw_signals, target_v_centers = functions.filter_signals_by_nucleus(spectra_peaks, v, nuclei_types, PLOT_NUCLEUS, tolerance_hz=tolerance_Hz
    )

# --- CRITICAL CHECK FOR ZERO SIGNALS ---
except ValueError as err:
    print("\n" + "=" * 80)
    print(">>> CRITICAL ERROR: NO NMR TRANSITIONS FOUND FOR PLOTTING <<<")
    print(err)
    print(f"Target Nucleus: {PLOT_NUCLEUS} | Current Tolerance: {tolerance_Hz:.1f} Hz")
    print("Fixes:")
    print(f"  1. INCREASE 'tolerance_Hz' (currently {tolerance_Hz:.1f} Hz).")
    print("  2. CHANGE 'ppm_positions' of the target nucleus closer to 0.")
    print("=" * 80 + "\n")
    raise

print(f"Plotting for {PLOT_NUCLEUS}. Found {filtered_raw_signals.shape[1]} transitions near centers: {target_v_centers}")

# COMBINES SIGNALS CLOSE TOGETHER (Group the filtered signals)
# ---------------------------------------------------------------------------------------------------------------------#

combined_signals_filt = functions.combine_close_signals(filtered_raw_signals, threshold_hz=threshold_hz)


# --- POST-COMBINATION FREQUENCY SHIFT (Final correction of grouped signals) ---
# ---------------------------------------------------------------------------------------------------------------------#
if FREQUENCY_SCALING_MODE and combined_signals_filt.size > 0:
    print("\nApplying final shift correction to combined signals: Reverting the nucleus-specific Hz shift.")
    combined_signals_filt = functions.revert_frequency_shift(combined_signals_filt, v, v_shift_hz)
    print("Combined signals successfully reverted to the correct, un-shifted scale.")
    final_print_message = f"Filtered, combined and shifted to original scale signals for {PLOT_NUCLEUS} (Hz, Intensity):\n"
else:
    final_print_message = f"Filtered, combined signals for {PLOT_NUCLEUS} (Hz, Intensity):\n"


# ---------------------------------------------------------------------------------------------------------------------#
# --- FREQUENCY SUBTRACTION OPTION ---
# ---------------------------------------------------------------------------------------------------------------------#
display_signals = functions.apply_base_frequency_subtraction(
    combined_signals_filt, spectrometer_1H_MHz, PLOT_NUCLEUS, subtract_base=SUBTRACT_BASE_FREQUENCY
)

if SUBTRACT_BASE_FREQUENCY and display_signals.size > 0:
    base_ref_freq_Hz = functions.get_spectrometer_frequencies(spectrometer_1H_MHz)[PLOT_NUCLEUS]
    freq_column_label = "Offset Freq (Hz)"
    final_print_message = f"Filtered & combined signals for {PLOT_NUCLEUS} (Offset relative to {base_ref_freq_Hz/1e6:.3f} MHz carrier):\n"
else:
    freq_column_label = "Absolute Freq (Hz)"
    final_print_message = f"Filtered & combined signals for {PLOT_NUCLEUS} (Absolute Hz):\n"


# ---------------------------------------------------------------------------------------------------------------------#
# --- FINAL RESULT ---
# ---------------------------------------------------------------------------------------------------------------------#
# Print the final result using the customized message
print(final_print_message)
print(f"{'Frequency (Hz)':<20} {'Intensity':<20}")
for freq, intensity in display_signals:
    print(f"{freq:<20.10f} {intensity:<20.10f}")
print("-" * 40)


# end execution time
# ---------------------------------------------------------------------------------------------------------------------#
end_time = time.time()    # 3. Record the end time
elapsed_time = (end_time - start_time)/60

print(f"\nExecution Time: {elapsed_time:.4f} minutes")


# ---------------------------------------------------------------------------------------------------------------------#
# --- AUTOMATIC JSON OUTPUT GENERATOR ---
# ---------------------------------------------------------------------------------------------------------------------#
if SAVE_JSON_OUTPUT:
    functions.export_signals_to_json(display_signals, OUTPUT_JSON_PATH, decimals=JSON_DECIMALS)
    print(f"Saved {display_signals.shape[0]} transitions ({JSON_DECIMALS} decimals) to: {OUTPUT_JSON_PATH}")


# PLOT GRAPH
# ---------------------------------------------------------------------------------------------------------------------#

# --- EXECUTION OF PLOT ---
if PLOT_COMBINED_SIGNALS:
    data_to_plot = display_signals
else:
    data_to_plot = filtered_raw_signals.T

functions.plot_nmr_spectrum(data_to_plot, threshold_hz, cutoff, PLOT_NUCLEUS, PLOT_COMBINED_SIGNALS, spectrometer_freqs_MHz)
