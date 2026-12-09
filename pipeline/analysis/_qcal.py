"""
_qcal.py: the Q-cal (discharge-only) reference runs of the manuscript, per forcing and basin.

Since 2026-12-04 Q-cal is the 1 km calibration on discharge alone over 2016-01-15..2021-12-15
(same gauges, warm-up and period as the SM+ET runs): exp23 (HYPER-P) and exp27 (EMO-1/CHIRPS).
The exp23 Rhine calibration is not finished, so the Rhine Q-cal (H) is still exp40
(0.0625 deg, 2012-2022), marked with an asterisk in the manuscript.
The earlier references (exp40 H, exp20/21 E; 0.0625 deg, longer periods) are kept as
QCAL_LONG for the calibration-period sensitivity.

Virtual experiment ids used in all tables: qcalH, qcalE.
"""
QCAL = {
    "qcalH": {"po": "exp23", "rhine": "exp40", "tugela": "exp23"},
    "qcalE": {"po": "exp27", "rhine": "exp27", "tugela": "exp27"},
}
QCAL_LONG = {"qcalH": "exp40", "qcalE": "exp21"}
# runs whose parameters come from another calibration id (Q-cal E long: calibrated as exp20)
CALIB_ID = {"exp21": "exp20"}


def source(exp, basin):
    """Experiment whose files hold the run `exp` in `basin` (exp itself unless a Q-cal label)."""
    return QCAL[exp][basin] if exp in QCAL else exp


def is_fallback(exp, basin):
    """True where Q-cal is not the 1 km, 2016-2021 calibration (Rhine H: exp40)."""
    return exp in QCAL and source(exp, basin) not in ("exp23", "exp27")
