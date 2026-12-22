"""Bind Aleph's mixed query to a radians-in, radians-out separation function."""
from types import FunctionType, MethodType

import numpy as np
from astropy.coordinates import SkyCoord, angular_separation
from astropy import units as u


def bind_field_angles(query):
    # Never patch the shared conda installation or another Query instance.
    method = query.query_mixed_cat.__func__
    if 'angular_separation' not in method.__code__.co_names:
        raise RuntimeError('Aleph field filter changed. Validate its angular units before use.')
    scope = dict(method.__globals__, angular_separation=angular_separation)
    bound = FunctionType(method.__code__, scope, method.__name__,
                         method.__defaults__, method.__closure__)
    bound.__kwdefaults__ = method.__kwdefaults__
    query.query_mixed_cat = MethodType(bound, query)
    verify_angles(bound.__globals__['angular_separation'])


def verify_angles(separation):
    # Include 32309 on 2026-12-20, an RA wrap, and a near-pole pair.
    lon, lat, other_lon, other_lat = np.deg2rad([
        [120.29561243, 359.99, 0], [44.89762702, 10, 89.9],
        [118.53887969, 0.01, 180], [43.66308186, 10, 89.9]])
    expected = SkyCoord(lon, lat, unit=u.rad).separation(
        SkyCoord(other_lon, other_lat, unit=u.rad)).rad
    actual = separation(lon, lat, other_lon, other_lat)
    if not np.allclose(actual, expected, rtol=1e-11, atol=1e-13):
        raise ValueError('Aleph angular separation failed radians regression check')
