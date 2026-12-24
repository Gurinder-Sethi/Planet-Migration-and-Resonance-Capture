from pathlib import Path
import numpy as np
import pandas as pd
import pytest

from src.analysis import classify_run, orbital_elements

DATA_DIR = Path(__file__).resolve().parent / "data"


def test_capture_21():
    df = pd.read_csv(DATA_DIR / "capture_21.csv")
    q = 2.86e-4 / 9.55e-4
    label, stats = classify_run(df, q=q)
    assert label == "2:1", f"Expected '2:1', got '{label}' (stats={stats})"


def test_passed():
    df = pd.read_csv(DATA_DIR / "passed.csv")
    label, stats = classify_run(df, q=0.3)
    assert label == "other", f"Expected 'other', got '{label}' (stats={stats})"


def test_circular_orbit():
    df = pd.DataFrame({
        "t": [0.0],
        "x0": [0.0], "y0": [0.0], "vx0": [0.0], "vy0": [0.0],
        "x1": [1.0], "y1": [0.0], "vx1": [0.0], "vy1": [2.0 * np.pi],
    })

    a, e, _, _ = orbital_elements(df, i=1, m=0.0)

    assert a[0] == pytest.approx(1.0, abs=1e-6)
    assert e[0] == pytest.approx(0.0, abs=1e-6)