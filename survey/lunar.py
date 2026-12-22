"""Geocentric illuminated fraction for the nightly and asteroid plots."""
import numpy as np
from astropy.coordinates import get_body, get_sun


def moon_illumination(obstime):
    sun = get_sun(obstime)
    moon = get_body("moon", obstime)
    elongation = sun.separation(moon)
    phase = np.arctan2(sun.distance * np.sin(elongation),
                       moon.distance - sun.distance * np.cos(elongation))
    return (1 + np.cos(phase).value) / 2
