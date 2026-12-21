#!/usr/bin/env python3
"""Recompute the submitted value, its error, its interval and its checks from the measured bits in this folder.

  python3 -u recompute.py        (run from this folder; Python 3 with numpy; no network)
"""
import os, sys, json, math, hashlib, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); P = lambda *a: print(*a, flush=True)
inp = json.load(open(HERE + "/inputs.json")); D = len(inp["signs"]); SG = np.array(inp["signs"], float); N = inp["shots_per_input_per_chunk"]; OBS = (52, 59, 72)
io = [inp["input_qubit_order"].index(q) for q in OBS]
assert all(SG[d] == (-1) ** sum(inp["inputs"][d][i] for i in io) for d in range(D)), "signs do not match the inputs"
SES = {os.path.basename(p)[8:18]: json.load(open(p)) for p in sorted(glob.glob(HERE + "/session_*.json"))}
EX = list(SES.values())[0]["exact_value"]["value"]; SRC = list(SES.values())[0]["exact_value"]["source"]
def chi2_sf(x, df):
    a = df / 2.0; h = x / 2.0; term = 1.0 / a; s = term; n = 0
    while term > 1e-17 * s and n < 10000:
        n += 1; term *= h / (a + n); s += term
    return 1.0 - math.exp(-h + a * math.log(h) - math.lgamma(a)) * s
def t_sf(x, df):
    c = math.exp(math.lgamma((df + 1) / 2) - math.lgamma(df / 2)) / math.sqrt(df * math.pi); u = np.linspace(abs(x), abs(x) + 200, 2_000_001)
    p = float(np.sum(c * (1 + u * u / df) ** (-(df + 1) / 2)) * (u[1] - u[0])); return p if x >= 0 else 1 - p
def t_isf(p, df):
    lo, hi = 0.0, 40.0
    for _ in range(60):
        mid = (lo + hi) / 2; lo, hi = (mid, hi) if t_sf(mid, df) > p else (lo, mid)
    return lo
def per_input(date, k, kind):
    z = np.load(f"{HERE}/{date}/chunk{k}_bits.npz"); return np.array([SG[d] * (1 - 2 * (z[f"{kind}_d{d}"].astype(np.int64).sum(1) % 2)).mean() for d in range(D)])
CH = {}
def chunk(date, k):
    if (date, k) not in CH: CH[(date, k)] = (per_input(date, k, "d"), per_input(date, k, "r"))
    return CH[(date, k)]
def ratio(keys):
    md = np.mean([chunk(*x)[0] for x in keys], 0); Fd = np.mean([chunk(*x)[1] for x in keys], 0); K = len(keys)
    m, F = float(md.mean()), float(Fd.mean()); sm = math.sqrt((1 - m * m) / (N["d"] * D * K)); sF = math.sqrt((1 - F * F) / (N["r"] * D * K)); f = m / F
    sh = math.sqrt(sm ** 2 + (f * sF) ** 2) / F; jk = np.array([np.delete(md, i).mean() / np.delete(Fd, i).mean() for i in range(D)]); sj = math.sqrt((D - 1) / D * ((jk - jk.mean()) ** 2).sum())
    return dict(m=m, sm=sm, F=F, sF=sF, f=f, sh=sh, sj=sj, e=max(sh, sj), md=md, Fd=Fd)
def tstat(r, c): return (r["m"] - c * r["F"]) / max(math.sqrt(r["sm"] ** 2 + (c * r["sF"]) ** 2), float((r["md"] - c * r["Fd"]).std(ddof=1) / math.sqrt(D)))
def interval(r, q):
    out = []
    for sgn in (-1, 1):
        lo, hi = r["f"], r["f"] + sgn * 2
        for _ in range(80):
            mid = (lo + hi) / 2; lo, hi = (mid, hi) if abs(tstat(r, mid)) < q else (lo, mid)
        out.append(lo)
    return out
P(f"Python {sys.version.split()[0]}, numpy {np.__version__}")
cf = [f for f in os.listdir(HERE + "/circuits") if f.endswith(".qasm")][0]; P(f"circuit file {cf}: sha256 {hashlib.sha256(open(HERE + '/circuits/' + cf, 'rb').read()).hexdigest()}")
maps = [json.dumps(s["qubit_map_logical_to_physical"], sort_keys=True) for s in SES.values()]; P(f"sessions: {', '.join(SES)}; same qubit map in every session: {len(set(maps)) == 1}; inputs: one file for all sessions")
ALL = []; tot_rec = tot_bal = 0; rows = []
for date, s in SES.items():
    FX = s["fixed_before_the_session"]; USED = s["chunks_used"]; ALLK = [j["chunk"] for j in s["jobs"] if "chunk" in j]
    P(f"\nSESSION {date}  opened {s['opened_utc'][:19]}Z  closed {s['closed_utc'][:19]}Z  device {s['device']}")
    for j in s["jobs"]:
        P(f"  {j['job_id']}  submitted {j['submitted_utc'][11:19]}  executed {j['executed_from_utc'][11:]} to {j['executed_to_utc'][11:]}  QPU {j['qpu_seconds_job_record']:>3} s  {j['role'].split(':')[0]}")
    rec = sum(j["qpu_seconds_job_record"] for j in s["jobs"]); bal = s["account_qpu_seconds_before"] - s["account_qpu_seconds_after"]; tot_rec += rec; tot_bal += bal
    P(f"  QPU seconds (whole jobs): {rec} by the job records; {bal:.0f} by the fall in the account balance ({s['account_qpu_seconds_before']:.0f} to {s['account_qpu_seconds_after']:.0f})")
    A0 = json.load(open(f"{HERE}/{date}/device_calibration_at_start.json")); B0 = json.load(open(f"{HERE}/{date}/device_calibration_at_end.json")); a, b = A0["properties"], B0["properties"]; phys = set(s["qubit_map_logical_to_physical"].values())
    gt = lambda p: {(g["gate"], tuple(g["qubits"]), x["name"]): x["value"] for g in p["gates"] for x in g["parameters"]}; ga, gb = gt(a), gt(b); czk = [k for k in ga if len(k[1]) == 2 and set(k[1]) <= phys]
    qt = lambda p: {(i, x["name"]): x["value"] for i, q in enumerate(p["qubits"]) if i in phys for x in q}; qa, qb = qt(a), qt(b)
    P(f"  device's published calibration: last update {a['last_update_date']} at the start, {b['last_update_date']} at the end; entries among the {len(phys)} qubits that differ: two-qubit {sum(ga[k] != gb.get(k) for k in czk)} of {len(czk)}; single-qubit and readout {sum(qa[k] != qb.get(k) for k in qa)} of {len(qa)}")
    for k in ALLK:
        r = ratio([(date, k)]); P(f"  chunk {k}{' (first, not used)' if k not in USED else '':<18} m {r['m']:.5f} ± {r['sm']:.5f}  F {r['F']:.5f} ± {r['sF']:.5f}  f {r['f']:.4f}")
    for i in range(1, len(USED) + 1):
        r = ratio([(date, k) for k in USED[:i]]); P(f"  stop check after {i} used chunk{'s' if i > 1 else ' '}: f {r['f']:.4f}, error {r['e']:.4f}, at or below {FX['target_error']}: {r['e'] <= FX['target_error']}")
    keys = [(date, k) for k in USED]; ALL += keys; r = ratio(keys); rows.append((date, r))
    P(f"  value: f {r['f']:.4f} ± {r['e']:.4f} (shot {r['sh']:.4f}, jackknife {r['sj']:.4f}); recorded at the time {s['recorded']['f']:.6f} ± {s['recorded']['error']:.6f}; from the exact value {tstat(r, EX):+.2f} errors")
    for nm, i in (("delta = 0 signal", 1), ("circuit signal", 0)):
        v = np.array([chunk(*x)[i].mean() for x in keys]); n = N["r" if i else "d"] * D; e = np.sqrt((1 - v ** 2) / n); w = 1 / e ** 2; mu = (w * v).sum() / w.sum(); c2 = float((w * (v - mu) ** 2).sum())
        P(f"  {nm} across used chunks: chi-square {c2:.2f} on {len(v) - 1}, p {chi2_sf(c2, len(v) - 1):.3f}")
    def ps(k, kind):
        z = np.load(f"{HERE}/{date}/chunk{k}_bits.npz"); return np.array([SG[d] * (1 - 2 * (z[f"{kind}_d{d}"].astype(np.int64).sum(1) % 2)).mean() for d in range(D)])
    Fs = {k: float(ps(k, "rs").mean()) for k in USED}; sFs = {k: math.sqrt((1 - Fs[k] ** 2) / (N["rs"] * D)) for k in USED}; med = float(np.median(list(Fs.values())))
    exc = [k for k in USED if Fs[k] < med - 3 * sFs[k]]
    P(f"  exclusion rule (150-shot delta = 0 signal per used chunk: {', '.join(f'{Fs[k]:.4f}' for k in USED)}; median {med:.4f}; excluded if more than 3 of its errors below): excluded {exc or 'none'}; recorded {s['chunks_excluded'] or 'none'}")
    md2 = np.mean([ps(k, "ds") for k in USED], 0); Fd2 = np.mean([ps(k, "rs") for k in USED], 0); m2, F2 = float(md2.mean()), float(Fd2.mean()); f2 = m2 / F2; K2 = len(USED)
    sh2 = math.sqrt((1 - m2 * m2) / (N["ds"] * D * K2) + f2 * f2 * (1 - F2 * F2) / (N["rs"] * D * K2)) / F2; jk2 = np.array([np.delete(md2, i).mean() / np.delete(Fd2, i).mean() for i in range(D)]); sj2 = math.sqrt((D - 1) / D * ((jk2 - jk2.mean()) ** 2).sum()); e2 = max(sh2, sj2)
    lo_, hi_ = FX["second_sample_condition"]["interval"]; ok2 = lo_ - 3 * e2 <= f2 <= hi_ + 3 * e2
    P(f"  pre-set condition, 150-shot sample: f {f2:.6f} ± {e2:.6f} against {lo_} to {hi_} (within 3 errors): passed {ok2}; recorded {s['recorded']['second_sample_f']:.6f}, passed {s['recorded']['second_sample_passed']}")
r = ratio(ALL)
P(f"\nPOOLED (all {len(ALL)} used chunks as one measurement; the jackknife is over the {D} inputs, common to all sessions)")
P(f"  f = {r['f']:.4f} ± {r['e']:.4f}   (m {r['m']:.6f} ± {r['sm']:.6f}; F {r['F']:.6f} ± {r['sF']:.6f}; shot {r['sh']:.4f}; jackknife {r['sj']:.4f}; the larger is used)")
mk = np.array([chunk(*x)[0].mean() for x in ALL]); Fk = np.array([chunk(*x)[1].mean() for x in ALL]); K = len(ALL); jc = np.array([np.delete(mk, a).sum() / np.delete(Fk, a).sum() for a in range(K)])
P(f"  jackknife over the {K} used chunks (reported): {math.sqrt((K - 1) / K * ((jc - jc.mean()) ** 2).sum()):.4f}")
lo, hi = interval(r, 1.0); P(f"  one standard error, exact ratio interval: {lo:.4f} to {hi:.4f}")
lo, hi = interval(r, t_isf(0.025, D - 1)); P(f"  95% interval ({D - 1} degrees of freedom): {lo:.4f} to {hi:.4f}")
z = tstat(r, EX); P(f"  against the exact value {EX} ({SRC}): reading minus exact {r['f'] - EX:+.5f} ({100 * (r['f'] - EX) / EX:+.2f}%); {z:+.2f} errors; two-sided p {2 * t_sf(abs(z), D - 1):.4f} ({D - 1} degrees of freedom)")
fs = np.array([x[1]["f"] for x in rows]); ss = np.array([x[1]["sh"] for x in rows]); w = 1 / ss ** 2; mu = (w * fs).sum() / w.sum(); c2 = float((w * (fs - mu) ** 2).sum())
P(f"  sessions against one value (shot errors; the inputs are common to all sessions): chi-square {c2:.2f} on {len(fs) - 1}, p {chi2_sf(c2, len(fs) - 1):.3f}")
P(f"  QPU seconds, three sessions: {tot_bal:.0f} by the account balance; {tot_rec} by the job records; shots in the value: circuit {N['d'] * D * K:,}, delta = 0 version {N['r'] * D * K:,}")
P("\nSENSITIVITY (reported, not conditions)")
P(f"  with one session removed: {', '.join(f'{d}: ' + format(ratio([x for x in ALL if x[0] != d])[chr(102)], '.4f') for d in SES)}")
P(f"  with one input removed: {min(np.delete(r['md'], i).mean() / np.delete(r['Fd'], i).mean() for i in range(D)):.4f} to {max(np.delete(r['md'], i).mean() / np.delete(r['Fd'], i).mean() for i in range(D)):.4f}")
ev = SG > 0; fe = 0.5 * (r["md"][ev].mean() + r["md"][~ev].mean()) / (0.5 * (r["Fd"][ev].mean() + r["Fd"][~ev].mean())); P(f"  input signs {int(ev.sum())} and {int((~ev).sum())}; with the two sign classes weighted equally: f = {fe:.4f}")
ra = ratio(ALL + [(d, 0) for d in SES]); P(f"  with the unused first chunks included: f = {ra['f']:.4f} ± {ra['e']:.4f}")
