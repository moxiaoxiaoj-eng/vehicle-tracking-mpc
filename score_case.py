"""Compute tracking and timing metrics for a completed CarSim run."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree


def read_columns(file, names):
    with file.open(encoding="utf-8-sig") as stream:
        header = stream.readline().strip().split(",")
        return np.loadtxt(stream, usecols=[header.index(v) for v in names],
                          delimiter=",", ndmin=2).T


def same_times(a, b, tol=1e-9):
    return len(a) == len(b) and np.allclose(a, b, rtol=0, atol=tol)


def rms(x):
    return float(np.sqrt(np.mean(x*x)))


def project(X, Y, yaw_deg, origin, path):
    ox, oy, psi = origin
    x = np.cos(psi)*(X-ox) + np.sin(psi)*(Y-oy)
    y = -np.sin(psi)*(X-ox) + np.cos(psi)*(Y-oy)
    nearest = cKDTree(path[:, 1:3]).query(np.column_stack((x, y)))[1]
    s0, x0, y0, a0 = path[nearest, :4].T
    s = s0 + (x-x0)*np.cos(a0) + (y-y0)*np.sin(a0)
    xr, yr, a = (np.interp(s, path[:, 0], path[:, j]) for j in (1, 2, 3))
    lateral = 1000*(-(x-xr)*np.sin(a) + (y-yr)*np.cos(a))
    psi_error = np.deg2rad(yaw_deg)-psi-a
    heading = np.rad2deg(np.arctan2(np.sin(psi_error), np.cos(psi_error)))
    return s, lateral, heading


def score(folder):
    folder = Path(folder)
    commit = json.loads((folder/"commit.json").read_bytes())
    case = json.loads((folder/"submitted.json").read_bytes())["scenario"]
    if not (commit["status"] == "COMPLETE" and commit["id"] == case["name"]+"_R01"
            and abs(commit["endTime"]-case["stop"]) < 1e-8):
        raise ValueError("Incomplete or mismatched run.")

    reference = json.loads((folder/"reference.json").read_bytes())
    path = np.asarray(reference["path"])
    origin = np.asarray(reference["origin"])

    native = read_columns(folder/"native.csv", ["t", "Xcg_TM", "Ycg_TM", "Yaw", "Vx", "Vy"])
    t, x, y, yaw, vx, vy = native
    n = round(1000*case["stop"])+1
    if not same_times(t, np.arange(n)/1000) or not np.isfinite(native).all():
        raise ValueError("Invalid vehicle log.")
    if not np.all(np.diff(path[:, 0]) > 0):
        raise ValueError("Non-monotone reference stations.")

    s, e, psi = project(x, y, yaw, origin, path)
    mask = (t >= case["controlStart"]) & (s >= case["scoreStartS"]) & (s <= case["scoreEndS"])
    indices = np.flatnonzero(mask)
    if not indices.size or np.any(np.diff(indices) != 1) or s[-1] <= case["scoreEndS"]:
        raise ValueError("Incomplete scoring window.")
    peak = indices[np.argmax(abs(e[mask]))]

    period = case["commandPeriod"]
    t_mpc, stamp, delta, cpu = read_columns(folder/"mpc.csv", ["t", "controlTime", "delta", "cpu"])
    tick = np.arange(round(1000*case["controlStart"]), n, round(1000*period))
    events = json.loads((folder/"control_events.json").read_bytes())["events"]
    decisions = t[tick]
    if not (same_times(t_mpc, t) and same_times(stamp[tick], decisions, 1e-8)
            and same_times([event["time"] for event in events], decisions, 1e-8)):
        raise ValueError("Control and vehicle logs do not align.")

    inside = mask[tick]
    cmd = np.rad2deg(delta[tick])
    # The first rate in the scoring window needs the preceding command.
    rate = np.diff(np.r_[0., cmd])/period
    core_ms = 1000*cpu[tick][inside]
    if not (inside.any() and np.isfinite(core_ms).all() and np.isfinite(cmd).all()):
        raise ValueError("Missing control data.")

    result = dict(
        key=case["name"], n_samples=int(mask.sum()), n_ticks=int(inside.sum()),
        rms_mm=rms(e[mask]), peak_mm=float(abs(e[peak])), signed_peak_mm=float(e[peak]),
        peak_s=float(t[peak]), peak_m=float(s[peak]), heading_deg=rms(psi[mask]),
        beta_deg=float(np.max(abs(np.rad2deg(np.arctan2(vy[mask], vx[mask]))))),
        rate_dps=rms(rate[inside]), core_median_ms=float(np.median(core_ms)),
        core_over_20_ms=int((core_ms > 20).sum()),
    )

    flags = {
        "fallback": [bool(e["output"][10]) for e in events],
        "unaccepted_plan": [not e["planAccepted"] for e in events],
        "last_qp_rejected": [not e["qpCheck"]["accepted"] for e in events],
        "friction_outside_prediction_range": [
            not (0.40 <= e["state"]["mu"] <= 0.90 and
                 0.40 <= e["state"]["predictionMu"] <= 0.90)
            for e in events
        ],
    }
    result["all_decisions"] = len(events)
    for name, values in flags.items():
        result[name + "_all"] = int(np.count_nonzero(values))
        result[name + "_scored"] = int(np.count_nonzero(np.asarray(values)[inside]))

    clock = folder/"callback_seconds.csv"
    if clock.exists():
        callbacks = np.loadtxt(clock, delimiter=",", ndmin=2)
        if callbacks.shape != (n, 6) or not np.isfinite(callbacks).all():
            raise ValueError("Invalid callback log.")
        samples = round(1000*period)
        start = tick[0] - samples + 1
        frames = 1000*callbacks[start:tick[-1]+1, :3].reshape(-1, samples, 3).sum(axis=(1, 2))[inside]
        result.update(callback_median_ms=float(np.median(frames)),
                      callback_over_20_ms=int((frames > 20).sum()))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    print(json.dumps(score(parser.parse_args().folder), indent=2, allow_nan=False))
