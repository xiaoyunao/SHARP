"""Select detections with clean extraction and image-pixel flags."""
import numpy as np

FLAG_COLUMNS = ("Flag", "Flag_ISO", "Flag_ISO_Num")


def clean_flags(table):
    clean = np.ones(len(table), dtype=bool)
    for name in FLAG_COLUMNS:
        if name in table.colnames:
            values = np.ma.asarray(table[name], dtype=float).filled(np.nan)
            clean &= np.isfinite(values) & (values == 0)
    return clean
