"""Test the conversion of PATMOS-x calibration coefficients."""

import pytest

from pygac.patmosx_coeff_reader import Translator


def _patmosx_coeffs(**overrides):
    """Make a set of PATMOS-x coefficients for a single-gain satellite."""
    coeffs = {"sat_name": "n06", "date_of_launch": 1979.4}
    for ch in ("1", "2", "3a"):
        coeffs.update({
            "ch{0}_low_gain_S0".format(ch): 0.1,
            "ch{0}_high_gain_S0".format(ch): 0.1,
            "ch{0}_high_gain_S1".format(ch): 0.01,
            "ch{0}_high_gain_S2".format(ch): 0.001,
            "ch{0}_dark_count".format(ch): 40,
            "ch{0}_gain_switches_count".format(ch): 500,
        })
    for i, ch in enumerate(("3b", "4", "5")):
        coeffs.update({
            "ch{0}_b0".format(ch): 1.0 + i,
            "ch{0}_b1".format(ch): -0.01 * (i + 1),
            "ch{0}_b2".format(ch): 0.0001 * (i + 1),
            "nu_{0}".format(ch): 900.0 + i,
            "ch{0}_Ns".format(ch): -3.0 - i,
            "a1_{0}".format(ch): -0.5 - i,
            "a2_{0}".format(ch): 1.0 + 0.001 * i,
        })
    for t in range(1, 5):
        for d in range(5):
            coeffs["PRT{0}_{1}".format(t, d)] = 270.0 if d == 0 else 0.01
    coeffs.update(overrides)
    return coeffs


def test_convert_thermal_channels():
    """Test that the thermal channel coefficients are converted."""
    pygac_coeffs = Translator.convert(_patmosx_coeffs())
    assert pygac_coeffs["channel_5"]["to_eff_blackbody_slope"] == pytest.approx(1 / 1.002)
    assert pygac_coeffs["channel_5"]["to_eff_blackbody_intercept"] == pytest.approx(2.5 / 1.002)
    assert pygac_coeffs["channel_5"]["centroid_wavenumber"] == 902.0


def test_convert_without_channel_5():
    """Test converting a satellite without channel 5 (AVHRR/1), given as zeros by PATMOS-x."""
    patmosx_coeffs = _patmosx_coeffs(a1_5=0.0, a2_5=0.0, ch5_b0=0.0, ch5_b1=0.0, ch5_b2=0.0,
                                     nu_5=0.0, ch5_Ns=0.0)
    pygac_coeffs = Translator.convert(patmosx_coeffs)
    assert pygac_coeffs["channel_5"] == pygac_coeffs["channel_4"]
    assert pygac_coeffs["channel_5"] is not pygac_coeffs["channel_4"]
