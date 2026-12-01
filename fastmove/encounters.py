"""Independent JPL CAD near-encounter search with local planetary perturbations."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import math
from pathlib import Path

from astropy import units as u
from astropy.coordinates import get_body_barycentric_posvel, solar_system_ephemeris
from astropy.time import Time
from numba import njit
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from inventory import save_json
from orbit_screen import ARCSEC_PER_RAD, AU_PER_LIGHT_DAY, observer_vectors, state


REF_JD = 2460000.5
PLANETS = ("sun", "mercury", "venus", "earth", "moon", "mars", "jupiter",
           "saturn", "uranus", "neptune", "pluto")
GM = np.array([132712440041.279419, 22031.868551, 324858.592, 398600.435507,
               4902.800118, 42828.375816, 126712764.1, 37940584.8418,
               5794556.4, 6836527.10058, 975.5]) * 86400**2 / 149597870.700**3
CONTEXT = None


@njit(cache=True)
def spline_positions(t, knots, c):
    i = min(max(np.searchsorted(knots, t)-1, 0), len(knots)-2)
    d = t-knots[i]
    return ((c[0,i]*d + c[1,i])*d + c[2,i])*d + c[3,i]


@njit(cache=True)
def force(t, y, knots, c):
    positions = spline_positions(t, knots, c)
    ax, ay, az = 0.0, 0.0, 0.0
    for i in range(len(GM)):
        x, yy, z = positions[i,0]-y[0], positions[i,1]-y[1], positions[i,2]-y[2]
        radius_sq = x*x+yy*yy+z*z
        f = GM[i] / (math.sqrt(radius_sq)*radius_sq)
        ax += f*x
        ay += f*yy
        az += f*z
    # Leading solar post-Newtonian correction in the test particle approximation.
    r = y[:3] - positions[0]
    i = min(max(np.searchsorted(knots, t)-1, 0), len(knots)-2)
    d = t - knots[i]
    sun_v = (3*c[0,i,0]*d+2*c[1,i,0])*d+c[2,i,0]
    v = y[3:] - sun_v
    radius = math.sqrt(np.dot(r,r))
    correction = (GM[0]/(AU_PER_LIGHT_DAY**2*radius**3)
                  * ((4*GM[0]/radius-np.dot(v,v))*r+4*np.dot(r,v)*v))
    return np.array([y[3],y[4],y[5],ax+correction[0],ay+correction[1],az+correction[2]])


def cad_rows(path):
    data = json.loads(path.read_text())
    return [dict(zip(data["fields"], values, strict=True)) for values in data["data"]]


def planetary_splines(kernel, lo, hi):
    knots = np.arange(math.floor(lo)-2, math.ceil(hi)+2, .5)
    time = Time(knots+REF_JD, scale="tdb", format="jd")
    with solar_system_ephemeris.set(str(kernel)):
        posvel = [get_body_barycentric_posvel(body, time) for body in PLANETS]
    positions = np.stack([p.xyz.to_value(u.au).T for p,_ in posvel], axis=1)
    sun_vel = posvel[0][1].xyz.to_value(u.au/u.day).T
    return knots, CubicSpline(knots, positions, axis=0).c, CubicSpline(knots, sun_vel, axis=0)


def solve(event):
    data, frames, jd, obs, knots, coeff, sun_vel = CONTEXT
    designation = event["des"]
    if designation not in data:
        return None, [designation, event["jd"], "missing_orbit"], []
    first, last = event["bounds"]
    tca = float(event["jd"]) - REF_JD
    element = data[designation]
    epoch = element[8] - REF_JD
    pos = spline_positions(epoch, knots, coeff)[0]
    particle = np.array(state(element, epoch+REF_JD)) + np.concatenate((pos, sun_vel(epoch)))
    if not np.isfinite(particle).all():
        return None, [designation, event["jd"], "invalid_orbit"], []
    query_times = jd[first:last] - REF_JD
    ta = min(query_times.min()-.07, tca)
    tb = max(query_times.max()+.001, tca)
    try:
        branches = {}
        for v in (ta,tb):
            if (v == ta and v >= epoch) or (v == tb and v <= epoch):
                continue
            sol = solve_ivp(force, (epoch,v), particle, args=(knots,coeff), method="DOP853",
                            rtol=3e-11, atol=1e-13, dense_output=True, max_step=4)
            if not sol.success:
                return None, [designation,event["jd"],str(sol.message)], []
            branches[v > epoch] = sol.sol

        def trajectory(t):
            values = np.empty((6,len(t)))
            for key,branch in branches.items():
                selected = (t>=epoch) if key else (t<epoch)
                if selected.any():
                    values[:,selected] = branch(t[selected])
            return values.T

        event_error = float(abs(np.linalg.norm(trajectory(np.array([tca]))[0,:3]
                                                - spline_positions(tca, knots, coeff)[3])
                                - float(event["dist"])))
        positions = trajectory(query_times)
        sun = np.array([spline_positions(t, knots, coeff)[0] for t in query_times])
        svel = sun_vel(query_times)
        observer = obs[first:last,:3] + sun
        observer_vel = obs[first:last,3:] + svel
        for _ in range(2):
            emission = query_times - np.linalg.norm(positions[:,:3]-observer,axis=1) / AU_PER_LIGHT_DAY
            positions = trajectory(emission)
        diff = positions[:,:3]-observer
        delta = np.linalg.norm(diff,axis=1)
        direction = diff/delta[:,None]
        vel = positions[:,3:] - observer_vel
        radial = np.sum(direction*vel, axis=1)
        rate = (np.linalg.norm(vel - radial[:,None]*direction, axis=1) / delta) * ARCSEC_PER_RAD/86400
        helio_vec = positions[:,:3]-sun
        r = np.linalg.norm(helio_vec,axis=1)
        cos_phase = np.clip(np.sum(helio_vec*direction,axis=1)/r, -1, 1)
        tan_half = np.sqrt((1-cos_phase)/np.maximum(1e-12,1+cos_phase))
        h, g = element[10:12]
        phi = (1-g)*np.exp(-3.33*tan_half**.63)+g*np.exp(-1.87*tan_half**1.22)
        mag = h + 5*np.log10(r*delta)-2.5*np.log10(np.maximum(phi,1e-20))
        result = []
        for i, frame in enumerate(frames[first:last]):
            if rate[i] < .89*2*frame["seeing_arcsec"]/frame["exptime"] or mag[i] > 23.5:
                continue
            pad = 1.0 if event_error < .0005 else 3.5
            if float(np.dot(direction[i], frame["center"])) < math.cos(math.radians(frame["half_diag_deg"]+pad)):
                continue
            x,y,z = direction[i]
            result.append((frame["night"],frame["key"],[designation, float(np.rad2deg(np.arctan2(y,x))%360),
                float(np.rad2deg(np.arcsin(z))),float(rate[i]),float(mag[i]),float(delta[i]),"JPL_CAD_NBODY"]))
        return event_error, None, result
    except (ValueError, FloatingPointError, np.linalg.LinAlgError) as exc:
        return None, [designation,event["jd"],str(exc)], []


def encounters(inputs, inventory, out, workers):
    global CONTEXT
    all_frames = []
    for path in sorted(inventory.glob("????????.json")):
        f = json.loads(path.read_text())
        all_frames.extend(dict(row, night=f["night"]) for row in f["frames"])
    all_frames.sort(key=lambda frame: frame["jd_mid"])
    if not all_frames:
        raise ValueError("no frame metadata found")
    jd, obs = observer_vectors([f["jd_mid"] for f in all_frames], inputs/"de432s.bsp", inputs/"iers.all")
    available = []
    missing = []
    recs = np.load(inputs/"records.npy", mmap_mode="r")
    elements = np.load(inputs/"elements.npy", mmap_mode="r")
    selected = {r["id"].decode(): ix for ix,r in enumerate(recs) if r["src"] == 1}
    orbits = {}
    for e in cad_rows(inputs/"jpl-cad.json"):
        tca = float(e["jd"])
        # Widen the event interval as a function of v_infinity and closest range.
        v_au_d = max(1.5,float(e["v_inf"] or 1.5)) * 86400/149597870.7
        days = float(np.clip(math.sqrt(max(0.0,.04**2-float(e["dist"])**2))/v_au_d, 3, 10))
        a,b = np.searchsorted(jd, (tca-days,tca+days))
        if a==b:
            continue
        if e["des"] not in selected:
            missing.append([e["des"],e["jd"],"missing_orbit"])
            continue
        available.append(dict(e,bounds=[int(a),int(b)]))
        orbits[e["des"]] = np.array(elements[selected[e["des"]]])
    epoch = np.array([o[8] for o in orbits.values()])
    knots, coefficients, sun_vel = planetary_splines(inputs/"de432s.bsp",
        min(jd[0], epoch.min())-REF_JD, max(jd[-1], epoch.max())-REF_JD)
    force(knots[2], np.array([1.2, .2, .1, .0, .02, .0]), knots, coefficients)
    CONTEXT = (orbits, all_frames, jd, obs, knots, coefficients, sun_vel)
    result = defaultdict(lambda:defaultdict(dict))
    errors = []
    n_rows = 0
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for event,(distance_error, issue, rows) in zip(available, pool.map(solve,available,chunksize=4), strict=True):
            if issue:
                missing.append(issue)
            else:
                errors.append([event["des"],event["jd"],distance_error])
            for night, frame, record in rows:
                result[night][frame][record[0]] = record
                n_rows += 1
    save_json(out, {night:{key:list(objects.values()) for key,objects in rows.items()}
                    for night,rows in result.items()})
    save_json(out.with_name("cad_status.json"),dict(events=len(errors)+len(missing),
        integrated=len(errors),failed=missing, rows=n_rows, event_distance_model_minus_jpl_au=errors,
        fields_covered=len(all_frames)))
    print("cad",len(available),"events",n_rows,"matches",len(missing),"failures",flush=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("inputs",type=Path)
    p.add_argument("inventory",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--workers",type=int,default=8)
    a=p.parse_args()
    encounters(a.inputs,a.inventory,a.out,a.workers)


if __name__=="__main__":
    import multiprocessing as mp
    mp.set_start_method("fork")
    main()
