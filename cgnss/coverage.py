"""Local-only clock and coverage audit for the UrbanNav export formats.

Reports aggregate coverage, not positions or per-epoch sensor messages.
This is a file-format audit, not a GNSS/IMU alignment calibration.
"""
import argparse
from bisect import bisect_right
from collections import Counter
import csv
from datetime import datetime, timezone
from decimal import Decimal
import json
from pathlib import Path
from statistics import median
import zipfile

NS = 10**9
GPS_UNIX_OFFSET = 315964800


def ns_decimal(text):
    value = Decimal(text) * NS
    if not value.is_finite() or value != value.to_integral_value():
        raise ValueError("timestamp must be finite at nanosecond precision")
    return int(value)


def gps_fields_to_utc_ns(fields, gps_utc):
    y, m, d, hour, minute = map(int, fields[:5])
    base = int(datetime(y, m, d, hour, minute, tzinfo=timezone.utc).timestamp())
    sec = ns_decimal(fields[5])
    if not 0 <= sec < 60 * NS:
        raise ValueError("GPS time is continuous and must use ordinary minute fields")
    return (base - gps_utc) * NS + sec


def read_imu(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        required = {"%time", "field.header.stamp", "field.angular_velocity.x",
                    "field.linear_acceleration.x"}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError("unexpected ROS export schema")
        return [(int(r["field.header.stamp"]), int(r["%time"])) for r in reader]


def read_truth(path, gps_utc):
    with path.open(encoding="ascii") as f:
        if f.readline().split()[:3] != ["UTCTime", "Week", "GPSTime"]:
            raise ValueError("unexpected reference schema")
        if f.readline().split()[:3] != ["(sec)", "(weeks)", "(sec)"]:
            raise ValueError("unexpected reference units")
        times = []
        for line in f:
            if not line.strip():
                continue
            utc, week, sow, *_ = line.split()
            t, w, s = ns_decimal(utc), Decimal(week), ns_decimal(sow)
            if not w.is_finite() or w != w.to_integral_value() or w < 0 or not 0 <= s < 604800*NS:
                raise ValueError("invalid GPS week/seconds")
            if t != (GPS_UNIX_OFFSET + int(w)*604800 - gps_utc) * NS + s:
                raise ValueError("reference GPS and UTC disagree")
            times.append(t)
    return times


def read_rover(lines, gps_utc):
    version = next(lines).decode("ascii").strip()
    if not version.startswith(("3.02", "3.03")) or "OBSERVATION DATA" not in version:
        raise ValueError("expected RINEX 3.02/3.03 observation data")
    scale = None
    systems = {}
    prev = None
    for raw in lines:
        line = raw.decode("ascii").rstrip("\r\n")
        label = line[60:].strip()
        if label == "TIME OF FIRST OBS":
            scale = line[:60].split()[-1]
        elif label == "SYS / # / OBS TYPES":
            sys = line[:1].strip()
            if sys:
                count, *codes = line[3:60].split()
                systems[sys] = [int(count), codes]
                prev = sys
            elif prev:
                systems[prev][1].extend(line[:60].split())
        elif label == "END OF HEADER":
            break
    else:
        raise ValueError("RINEX header incomplete")
    if scale != "GPS" or not systems:
        raise ValueError("missing observation codes or unsupported time scale")
    if any(n != len(codes) for n, codes in systems.values()):
        raise ValueError("incomplete observation code declarations")
    ts, event_flags = [], Counter()
    for raw in lines:
        if raw.startswith(b">"):
            parts = raw[1:].decode("ascii").split()
            flag = int(parts[6])
            event_flags[flag] += 1
            if flag == 0:
                ts.append(gps_fields_to_utc_ns(parts, gps_utc))
    return ts, {k: v[1] for k, v in systems.items()}, dict(event_flags)


def summary(times):
    if not times:
        raise ValueError("empty times")
    deltas = [b-a for a, b in zip(times, times[1:])]
    pos = [x for x in deltas if x > 0]
    return {"rows": len(times), "duration_s": (max(times)-min(times))/NS,
            "nonpositive_steps": len(deltas)-len(pos),
            "median_step_ms": median(pos)/1e6 if pos else None,
            "max_step_ms": max(pos)/1e6 if pos else None}


def overlap(epochs, reference, arrivals):
    """Count range coverage; report delivery-time age without look-ahead."""
    lo, hi = min(reference), max(reference)
    arr = sorted(arrivals)
    ages = []
    for t in epochs:
        if lo <= t <= hi and arr[0] <= t <= arr[-1]:
            j = bisect_right(arr,t)-1
            ages.append(t-arr[j])
    return {"inside_both_time_ranges": len(ages),
            "median_preceding_imu_arrival_age_ms": median(ages)/1e6 if ages else None,
            "max_preceding_imu_arrival_age_ms": max(ages)/1e6 if ages else None}


def audit(path, gps_utc):
    imu = read_imu(path/"imu.csv")
    stamps, arrivals = map(list, zip(*imu))
    truth = read_truth(path/"truth.txt", gps_utc)
    out = {"imu_stamp": summary(stamps), "imu_arrival": summary(arrivals),
           "imu_arrival_before_stamp_count": sum(a < t for t,a in imu),
           "reference": summary(truth), "rover": {}}
    with zipfile.ZipFile(path/"gnss.zip") as z:
        for name in z.namelist():
            if not name.endswith(".obs"):
                continue
            with z.open(name) as f:
                ts, codes, flags = read_rover(f, gps_utc)
            out["rover"][Path(name).name] = {**summary(ts), **overlap(ts, truth, arrivals),
                                           "declared_signals": codes, "epoch_flags": flags}
    if not out["rover"]:
        raise ValueError("no observation archives")
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("local_data",type=Path)
    p.add_argument("--gps-utc",type=int, required=True,
                   help="source-verified GPS minus UTC in seconds for this recording")
    args = p.parse_args()
    print(json.dumps(audit(args.local_data,args.gps_utc),indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
