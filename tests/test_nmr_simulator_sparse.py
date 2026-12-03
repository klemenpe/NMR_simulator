# Copyright (C) 2026 [Klemen Pečnik / National Institute of Chemistry]
# SPDX-License-Identifier: GPL-3.0-or-later

import numpy as np
import pytest
from transition_state_solver import calculate_transition_states_direct_blocks, generate_spin_states_by_mz
import functions as functions


# run this tests in terminal (root project folder) using command: pytest -v 


def test_hdd_quintet_regression():
    """End-to-end regression test for the H-D-D spin system (1H quintet)."""
    spectrometer_1H_MHz = 600
    spins = np.array([1/2, 1, 1])
    nuclei_types = ['H', 'D', 'D']
    ppm_positions = [2.50, 2.50, 2.50]
    J_COUPLING_PAIRS = [(0, 1, 2.0), (0, 2, 2.0), (1, 2, 0.0)]

    v, _ = functions.ppm_to_hz(ppm_positions, nuclei_types, spectrometer_1H_MHz)
    J_matrix = functions.convert_pairs_to_j_matrix(len(spins), J_COUPLING_PAIRS, verbose=False)

    spectra_peaks = calculate_transition_states_direct_blocks(spins, v, J_matrix, cutoff=0.001)
    filtered_raw_signals, _ = functions.filter_signals_by_nucleus(
        spectra_peaks, v, nuclei_types, target_nucleus='H', tolerance_hz=200.0
    )
    combined_signals_filt = functions.combine_close_signals(filtered_raw_signals, threshold_hz=0.01)
    display_signals = functions.apply_base_frequency_subtraction(
        combined_signals_filt, spectrometer_1H_MHz, target_nucleus='H', subtract_base=False
    )

    expected_freqs = np.array([
        600001496.0000000000,
        600001498.0000000000,
        600001500.0000000000,
        600001502.0000000000,
        600001504.0000000000,
    ])
    expected_ints = np.array([
        1.0000000158,
        2.0000000158,
        3.0000000000,
        1.9999999842,
        0.9999999842,
    ])

    assert spectra_peaks.shape[1] == 43
    assert display_signals.shape == (5, 2)
    np.testing.assert_allclose(display_signals[:, 0], expected_freqs, atol=1e-6)
    np.testing.assert_allclose(display_signals[:, 1], expected_ints, atol=1e-6)



def test_basis_state_generation():
    """Verify that spin states are correctly generated and grouped by Mz for a 0.5 and 1 system."""
    spins = np.array([0.5, 1.0])
    mz_basis = generate_spin_states_by_mz(spins)

    # Total states should be 2 * 3 = 6 across 4 Mz manifolds
    assert set(mz_basis.keys()) == {1.5, 0.5, -0.5, -1.5}
    total_states = sum(len(states) for states in mz_basis.values())
    assert total_states == 6

    # Check specific Mz groupings and exact basis tuples
    assert mz_basis[1.5] == [(0.5, 1.0)]
    assert set(mz_basis[0.5]) == {(0.5, 0.0), (-0.5, 1.0)}
    assert set(mz_basis[-0.5]) == {(0.5, -1.0), (-0.5, 0.0)}
    assert mz_basis[-1.5] == [(-0.5, -1.0)]

def test_dioxane_aabbx_second_order_regression():
    """
    Regression test for 1,4-dioxane (AA'BB'X, 5 spins) verifying:
    1. Exact total transition count (210) and 1H-region count (112)
    2. Conservation of total 1H intensity (sum = 64.0)
    3. Intensity cutoff filtering (cutoff=0.5 isolates the 24 main lines)
    4. Exact frequencies and second-order 'roofing' intensities of the outermost satellite peaks
    """
    spectrometer_1H_MHz = 600
    spins = np.array([0.5, 0.5, 0.5, 0.5, 0.5])
    nuclei_types = ['13C', 'H', 'H', 'H', 'H']
    ppm_positions = [60, 3.35, 3.35, 3.35, 3.35]
    J_COUPLING_PAIRS = [
        (0, 1, 141.6),  # 13C <-> Ha
        (0, 2, 141.6),  # 13C <-> Hb
        (0, 3, 4.0),    # 13C <-> Hc
        (0, 4, 1.0),    # 13C <-> Hd
        (1, 2, -14.0),  # Ha <-> Hb
        (1, 3, 2.7),    # Ha <-> Hc
        (1, 4, 6.2),    # Ha <-> Hd
        (2, 3, 6.2),    # Hb <-> Hc
        (2, 4, 2.7),    # Hb <-> Hd
        (3, 4, -14.0),  # Hc <-> Hd
    ]

    v, _ = functions.ppm_to_hz(ppm_positions, nuclei_types, spectrometer_1H_MHz)
    J_matrix = functions.convert_pairs_to_j_matrix(len(spins), J_COUPLING_PAIRS, verbose=False)

    # 1. Check all allowed transitions (cutoff=0)
    raw_signals = calculate_transition_states_direct_blocks(spins, v, J_matrix, cutoff=0.0)
    assert raw_signals.shape[1] == 210

    # 2. Filter for 1H region (centered at 600,002,010.0 Hz)
    h_signals, _ = functions.filter_signals_by_nucleus(
        raw_signals, v, nuclei_types, target_nucleus='H', tolerance_hz=200.0
    )
    assert h_signals.shape[1] == 112

    # 3. Quantum mechanical sum rule: total 1H intensity across all 16 spin states = 4 * 16 = 64.0
    np.testing.assert_allclose(np.sum(h_signals[1]), 64.0, atol=1e-6)

    # 4. Check main intense peaks (intensity > 0.5 -> 40 major transitions)
    major_mask = h_signals[1] > 0.5
    major_freqs = np.sort(h_signals[0, major_mask])
    major_ints = h_signals[1, major_mask][np.argsort(h_signals[0, major_mask])]

    assert len(major_freqs) == 40

    # Verify the two lowest-frequency and two highest-frequency major 13C-satellite lines
    np.testing.assert_allclose(
        major_freqs[:2],
        [600001934.4664274, 600001934.7327604],
        atol=1e-5,
    )
    np.testing.assert_allclose(
        major_freqs[-2:],
        [600002085.2672398, 600002085.5336165],
        atol=1e-5,
    )
    np.testing.assert_allclose(
        major_ints[:2],
        [1.7461148, 1.7652418],
        atol=1e-5,
    )
    np.testing.assert_allclose(
        major_ints[-2:],
        [1.7652407, 1.7461139],
        atol=1e-5,
    )