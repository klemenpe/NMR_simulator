# NMR SIMULATOR DENSE
# ---------------------------------------------------------------------------------------------------------------------#
# Copyright (C) 2026 [Klemen Pečnik / National Institute of Chemistry]
# SPDX-License-Identifier: GPL-3.0-or-later
#
# ---------------------------------------------------------------------------------------------------------------------#
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Cursor
import matplotlib as mpl
import itertools
import time

mpl.rcParams['pdf.fonttype'] = 42 # za pdf matplotlib
plt.rcParams.update({'font.size': 8}) # fontsize za matplotlib

__version__ = "1.2.2" 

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
PLOT_COMBINED_SIGNALS = True   # If True, closely spaced transitions are grouped into one peak. Else False
tolerance_Hz = 200.0            # Max deviation (in Hz) from Larmor frequency to include a transition in the spectrum

# 2. NUMERICAL STABILIZATION SETTINGS
# To prevent numerical artifacts when shifts are near 0 ppm, we apply a temporary uniform shift.
# This trick stabilizes the Full Hamiltonian calculation without changing the physics of the coupling.
FREQUENCY_SCALING_MODE = False  # True
SCALING_SHIFT_PPM = 1  # Artificially shift all signals by 1 ppm for calculation stability. The results will be shifted back by -1 ppm before plotting.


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


# example 2: 1,4-dioxane AA'BB'X spin system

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

# 3. TRANSITION FILTERING
cutoff = 0.001    # Intensity cutoff for raw transitions (lower value shows more peaks)
treshold_hz = 0.01 # Threshold (in Hz) for combining peaks if PLOT_COMBINED_SIGNALS is True

# =====================================================================================================================#


# Constants for Gyromagnetic Ratios (MHz/T)
_GAMMA_MAP = {
    'H': 42.577478461,  # Proton
    '13C': 10.7083991,  # Carbon-13
    'D': 6.53569888,    # Deuterium
    '19F': 40.078,     # Fluorine-19
    '31P': 17.2349,     # Phosphorus-31
    '29Si': -8.4650,    # Silicon-29
}

# ---------------------------------------------------------------------------------------------------------------------#
# --- SIMULATION FUNCTIONS --- (Moved below parameters for better user focus)
# ---------------------------------------------------------------------------------------------------------------------#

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


def generate_spin_states(spins):
    """
    Generates all possible combinations of mI values for a given set of spins.
    The order of mI values for each spin is assumed to be descending
    (e.g., for spin 1/2: [1/2, -1/2], for spin 1: [1, 0, -1]).
    """
    all_m_values = []
    for s in spins:
        if s == 0.5:
            all_m_values.append([0.5, -0.5])
        elif s == 1:
            all_m_values.append([1.0, 0.0, -1.0])
        else:
            raise ValueError(f"Unsupported spin value: {s}. Only 1/2 and 1 are supported.")

    # Use itertools.product to get all combinations
    states = list(itertools.product(*all_m_values))
    return states

#  transition matrix
def construct_transition_matrix(spins):
    """
    Constructs the allowed transition matrix based on NMR selection rules.
    An allowed transition means only one nucleus's mI value changes by +/- 1.

    Args:
        spins (np.array): Array of spin values for each nucleus (e.g., [0.5, 1]).

    Returns:
        np.array: The transition matrix where 1 indicates an allowed transition, 0 otherwise.
    """
    all_states = generate_spin_states(spins)
    num_states = len(all_states)
    T = np.zeros((num_states, num_states), dtype=int)

    # Optimized loop: only calculate upper triangle and then add the lower.
    # This also avoids checking i == j, as i < j naturally.
    for i in range(num_states):
        for j in range(i + 1, num_states):  # Start j from i + 1
            state1 = all_states[i]  # final state
            state2 = all_states[j]  # initial state

            diff_count = 0
            allowed_change_magnitude = True

            for k in range(len(spins)):  # Iterate through each nucleus
                diff = state1[k] - state2[k]

                if diff != 0:
                    diff_count += 1
                    # Check if the change is exactly +/- 1.0 for this nucleus
                    if not np.isclose(abs(diff), 1.0):  # Use np.isclose for float comparison
                        allowed_change_magnitude = False
                        break  # Not an allowed +/-1 change for this nucleus

            # If exactly one nucleus changed, and that change was +/-1
            if diff_count == 1 and allowed_change_magnitude:
                T[i, j] = 1  # Set upper triangle
    T += T.T  # Add the lower triangle by transposing and adding
    return T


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


def construct_j_matrix(spins, J_COUPLING_PAIRS):
    """
    Constructs the symmetric J-coupling matrix (Hz) from a list of coupling pairs.
    Also prints the resulting matrix to the console for user verification.
    
    Args:
        spins (np.array): Array of spin values for each nucleus.
        J_COUPLING_PAIRS (list): List of (index i, index j, J value) tuples.
        
    Returns:
        np.array: The symmetric J matrix.
    """
    print("-" * 30)
    print(">>> J-COUPLING MATRIX CONSTRUCTION <<<")
    nspins = len(spins)
    J = np.zeros((nspins, nspins))

    for i, j, j_val in J_COUPLING_PAIRS:
        # Set symmetric matrix elements (J_ij = J_ji)
        if i == j:
            print(f"Warning: Ignoring J-coupling for atom to itself at index {i}.")
            continue
        if i >= nspins or j >= nspins:
            raise IndexError(f"J-coupling index out of bounds: ({i}, {j}). Max index is {nspins - 1}.")

        J[i, j] = j_val
        J[j, i] = j_val

    # Display J Matrix for verification
    print("\nCalculated J Matrix (Hz):")
    # Use np.array_str for a cleaner, centered display of the matrix
    print(np.array_str(J, precision=1, suppress_small=True))
    print("-" * 30)
    
    return J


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


# ---------------------------------------------------------------------------------------------------------------------#
# --- MAIN PROGRAM EXECUTION ---
# ---------------------------------------------------------------------------------------------------------------------#

# 1. PREPARE PPM INPUTS and TRACK SHIFTS
initial_ppm_positions = np.array(ppm_positions)
shift_ppm_value = SCALING_SHIFT_PPM if FREQUENCY_SCALING_MODE else 0
scaled_ppm_positions = initial_ppm_positions + shift_ppm_value

print(f"PPM Positions Original: {initial_ppm_positions}")
print(f"PPM Positions Shifted for Calculation: {scaled_ppm_positions}")

v_un_shifted, freq_MHz_map = ppm_to_hz(initial_ppm_positions, nuclei_types, spectrometer_1H_MHz)
v, _ = ppm_to_hz(scaled_ppm_positions, nuclei_types, spectrometer_1H_MHz)  # v for Hamiltonian

# Calculate the precise Hz shift applied to each Larmor frequency
v_shift_hz = v - v_un_shifted 
print(f"Un-shifted Larmor Frequencies (v_un_shifted, Hz): {v_un_shifted}")
print(f"Calculated Larmor Frequencies for Hamiltonian (v, Hz): {v}")
print(f"Hz Shift Applied to Each Nucleus (v_shift_hz): {v_shift_hz}")
print("-" * 30)

# --- J MATRIX CONSTRUCTION ---
J = construct_j_matrix(spins, J_COUPLING_PAIRS)

# Define Pauli matrices (including spin-1)
sigma_x_half = np.array([[0, 1/2], [1/2, 0]])
sigma_y_half = np.array([[0, -1j/2], [1j/2, 0]])
sigma_z_half = np.array([[1/2, 0], [0, -1/2]])
unit_half = np.array([[1, 0], [0, 1]])

# Spin 1 matrices
sigma_x_1 = np.array([[0, np.sqrt(2)/2, 0], [np.sqrt(2)/2, 0, np.sqrt(2)/2], [0, np.sqrt(2)/2, 0]])
sigma_y_1 = np.array([[0, (-1j*np.sqrt(2))/2, 0], [(1j*np.sqrt(2))/2, 0, (-1j*np.sqrt(2))/2], [0, (1j*np.sqrt(2))/2, 0]])
sigma_z_1 = np.array([[1, 0, 0], [0, 0, 0], [0, 0, -1]])
unit_1 = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1]])

# DEFINE OPERATORS
# ----------------------------------------------------------#
nspins = len(v)  # number of spins
nspins_half = np.count_nonzero(spins == 1/2)  # count number of 1/2 spins
nspins_one = np.count_nonzero(spins == 1)  # count number of 1 spins

# construct spin operators

size_states = 2**nspins_half * 3**nspins_one  # size of matrix for all possible states

L = np.empty((3, nspins, size_states, size_states), dtype=np.complex128)  # preaalocate space

for n in range(nspins):
    Lx_current = 1
    Ly_current = 1
    Lz_current = 1
    for k in range(nspins):
        if k == n:
            if spins[n] == 1/2:
                Lx_current = np.kron(Lx_current, sigma_x_half)
                Ly_current = np.kron(Ly_current, sigma_y_half)
                Lz_current = np.kron(Lz_current, sigma_z_half)
            elif spins[n] == 1:
                Lx_current = np.kron(Lx_current, sigma_x_1)
                Ly_current = np.kron(Ly_current, sigma_y_1)
                Lz_current = np.kron(Lz_current, sigma_z_1)
        else:
            if spins[k] == 1/2:
                Lx_current = np.kron(Lx_current, unit_half)
                Ly_current = np.kron(Ly_current, unit_half)
                Lz_current = np.kron(Lz_current, unit_half)
            elif spins[k] == 1:
                Lx_current = np.kron(Lx_current, unit_1)
                Ly_current = np.kron(Ly_current, unit_1)
                Lz_current = np.kron(Lz_current, unit_1)

    L[0, n] = Lx_current
    L[1, n] = Ly_current
    L[2, n] = Lz_current

# constructing operator for spin-spin coupling interactions

L_T = L.transpose(1, 0, 2, 3)
Lproduct = np.tensordot(L_T, L, axes=((1, 3), (0, 2))).swapaxes(1, 2)

# calculate hamiltonian first part
Lz = L[2]  # spin-spin coupling interactions in z axis Lz
H = np.tensordot(v, Lz, axes=1)

# calculate hamiltonian second part and combine with first part
scalars = 0.5 * J
H += np.tensordot(scalars, Lproduct, axes=2)

# --- AUTOMATIC TRANSITION MATRIX GENERATION FROM FUNCTION---
T = construct_transition_matrix(spins)

# Diagonalize and find transition intensities and energies
E, V = np.linalg.eigh(H)
V = V.real
I = np.square(V.T.dot(T.dot(V)))
I_upper = np.triu(I)  # symmetry makes it possible to use only one half of the matrix for faster calculation
E_matrix = np.abs(E[:, np.newaxis] - E)
E_upper = np.triu(E_matrix)
combo = np.stack([E_upper, I_upper])
iv = combo.reshape(2, I.shape[0] ** 2).T

# Filter raw peaks by intensity
peaklist = iv[iv[:, 1] >= cutoff]

# Raw signals array: [Hz, Intensity]
simulated_signals = peaklist.T
print(f"simulated_signals: {simulated_signals}")

# ---------------------------------------------------------------------------------------------------------------------#
# --- SIGNAL FILTERING BASED ON PLOT_NUCLEUS ---
# ---------------------------------------------------------------------------------------------------------------------#

spectrometer_freqs_MHz = get_spectrometer_frequencies(spectrometer_1H_MHz)

# Find ALL center frequencies (v) for the PLOT_NUCLEUS
target_nucleus = PLOT_NUCLEUS
# Indices of the target nucleus type (e.g., indices 0 and 1 for 'H')
target_indices = [i for i, n_type in enumerate(nuclei_types) if n_type == target_nucleus]

if not target_indices:
    raise ValueError(f"Nucleus type {target_nucleus} not found in system setup.")

# Get all Larmor frequencies that belong to the target nucleus type (e.g., [1500 Hz, 600 Hz])
target_v_centers = v[target_indices]

# Use a tolerance large enough to catch all coupled signals, but small enough to exclude other nuclei
#tolerance_Hz = 300.0 

# Filter raw signals (simulated_signals is [2, N] Hz, Intensity)
raw_hz = simulated_signals[0]
is_target_signal = np.zeros(len(raw_hz), dtype=bool)

# Check proximity to ALL potential center frequencies
for center_freq in target_v_centers:
    # Use OR (|) to combine results: a signal is included if it's close to EITHER center
    is_target_signal = is_target_signal | np.isclose(raw_hz, center_freq, atol=tolerance_Hz, rtol=0.0)

filtered_raw_signals = simulated_signals[:, is_target_signal]

print(f"Plotting for {PLOT_NUCLEUS}. Found {filtered_raw_signals.shape[1]} transitions near centers: {target_v_centers}")

# --- NEW: CRITICAL CHECK FOR ZERO SIGNALS ---
if filtered_raw_signals.shape[1] == 0:
    print("\n" + "="*80)
    print(">>> CRITICAL ERROR: NO NMR TRANSITIONS FOUND FOR PLOTTING <<<")
    print("The simulation successfully calculated the transitions, but the plotting filter found zero signals.")
    print(f"Target Nucleus: {PLOT_NUCLEUS}")
    print(f"Calculated Larmor Frequencies (v) for target nucleus: {target_v_centers}")
    print(f"Current Tolerance: {tolerance_Hz:.1f} Hz")
    print("\nThis happens when the distance between the transitions and the Larmor frequency exceeds 'tolerance_Hz'.")
    print("The simplest fixes are:")
    print("1. INCREASE the 'tolerance_Hz' value (currently set to {tolerance_Hz:.1f} Hz).")
    print("2. CHANGE the 'ppm_positions' of the target nucleus to a value closer to 0.")
    print("="*80 + "\n")
    # Raise an error to halt execution cleanly and prevent the subsequent NaN/Inf plot error
    raise ValueError(f"No NMR transitions found within the {tolerance_Hz} Hz tolerance band for {PLOT_NUCLEUS}. See console output for guidance.")


# ---------------------------------------------------------------------------------------------------------------------#
# COMBINES SIGNALS CLOSE TOGETHER (Group the filtered signals)
# ---------------------------------------------------------------------------------------------------------------------#

simulated_signals_filt = filtered_raw_signals.T
simulated_signals_filt_sort = simulated_signals_filt[simulated_signals_filt[:,0].argsort()].T  # Sort by frequency

differences = np.abs(np.diff(simulated_signals_filt_sort[0]))
group_separators = np.where(differences > treshold_hz)[0] + 1
group_separators = np.concatenate([np.array([0]), group_separators, np.array([len(simulated_signals_filt_sort[0])])])

combined_arrays = []
for i in range(len(group_separators) - 1):
    sub_array = simulated_signals_filt_sort[:, group_separators[i]:group_separators[i+1]]
    
    # Calculate average frequency and sum intensity
    average_row = np.mean(sub_array[0], axis=0)
    sum_row = np.sum(sub_array[1] , axis=0)
    combined = np.vstack([average_row, sum_row])
    combined_arrays.append(combined)

combined_signals_filt = np.hstack(combined_arrays).T if combined_arrays else np.empty((0, 2))


# ---------------------------------------------------------------------------------------------------------------------#
# --- POST-COMBINATION FREQUENCY SHIFT (Final correction of grouped signals) ---
# ---------------------------------------------------------------------------------------------------------------------#
if FREQUENCY_SCALING_MODE and combined_signals_filt.size > 0:
    print("\nApplying final shift correction to combined signals: Reverting the nucleus-specific Hz shift.")
    
    # Iterate through the combined signals (which are still in the shifted Hz scale)
    for i in range(combined_signals_filt.shape[0]):
        combined_peak_freq_shifted = combined_signals_filt[i, 0] # Peak in shifted Hz

        # 1. Find the index of the closest Larmor frequency (using SHIFTED values 'v') 
        #    to determine which nucleus the peak belongs to.
        closest_nucleus_index = np.argmin(np.abs(combined_peak_freq_shifted - v))
        
        # 2. Get the specific Hz shift applied to that nucleus (v_shift_hz)
        correction_hz = v_shift_hz[closest_nucleus_index]
        
        # 3. Apply the correction by subtracting the shift. This moves the peak back 
        #    to its correct, un-shifted position relative to the original Larmor center.
        combined_signals_filt[i, 0] -= correction_hz
        
    print("Combined signals successfully reverted to the correct, un-shifted scale.")

    # Custom print message for when scaling was performed
    final_print_message = f"Filtered, combined and shifted to original scale signals for {PLOT_NUCLEUS} (Hz, Intensity):\n"
else:
    # Standard print message when scaling was NOT performed
    final_print_message = f"Filtered, combined signals for {PLOT_NUCLEUS} (Hz, Intensity):\n"


# ---------------------------------------------------------------------------------------------------------------------#
# --- FREQUENCY SUBTRACTION OPTION ---
# ---------------------------------------------------------------------------------------------------------------------#
display_signals = combined_signals_filt.copy()

if SUBTRACT_BASE_FREQUENCY and display_signals.size > 0:
    # Get base frequency in Hz for the target nucleus being plotted (e.g., ~800,000,000 Hz for 1H)
    spectrometer_freqs_Hz = get_spectrometer_frequencies(spectrometer_1H_MHz)
    base_ref_freq_Hz = spectrometer_freqs_Hz[PLOT_NUCLEUS]
    
    # Subtract base frequency from column 0 (frequencies)
    display_signals[:, 0] -= base_ref_freq_Hz
    
    freq_column_label = f"Offset Freq (Hz)"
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

# PLOT GRAPH
# ---------------------------------------------------------------------------------------------------------------------#

# --- EXECUTION OF PLOT ---
if PLOT_COMBINED_SIGNALS:
    data_to_plot = display_signals
else:
    data_to_plot = filtered_raw_signals.T

plot_nmr_spectrum(data_to_plot, treshold_hz, cutoff, PLOT_NUCLEUS, PLOT_COMBINED_SIGNALS, spectrometer_freqs_MHz)
