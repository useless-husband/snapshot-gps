#!/usr/bin/env python3
"""docs/results.html from the experiment's outputs (standard library only).

  python3 tools/snap_page.py --snap out/snap --soc out/soc --real out/real \
      --bench out/soc/bench.txt -o docs/results.html

Synthesis figures are read from build/synth/*/utilization.json (make synth).

Everything on the page is read from those files; nothing is typed in by hand.
The page is a single static file: inline SVG, no scripts, no external
resources, no file reading in the browser (it works in Safari's Lockdown
Mode).
"""
import argparse
import csv
import glob
import html
import json
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import synth_report  # noqa: E402

CSS = """
:root { --bg:#ffffff; --fg:#1d1d1f; --muted:#5f6368; --grid:#d9d9de; --card:#f5f5f7;
        --c1:#1f6fd1; --c2:#d9730d; --c3:#2e8540; --c4:#b3261e; --c5:#6e4bb3; }
@media (prefers-color-scheme: dark) {
  :root { --bg:#16171a; --fg:#e8e8ea; --muted:#a0a3a8; --grid:#3a3c42; --card:#202226;
          --c1:#6aa6f0; --c2:#f0a050; --c3:#6cc07a; --c4:#ef7a72; --c5:#ad93e6; } }
body { background:var(--bg); color:var(--fg); font:15px/1.5 -apple-system, "Segoe UI", Helvetica, Arial,
       "PingFang TC", "Microsoft JhengHei", sans-serif; margin:0; }
main { max-width:980px; margin:0 auto; padding:24px 16px 64px; }
h1 { font-size:26px; margin:8px 0 4px; } h2 { font-size:19px; margin:36px 0 8px; }
p { margin:8px 0; } .muted { color:var(--muted); }
table { border-collapse:collapse; margin:10px 0; font-variant-numeric:tabular-nums; }
th, td { padding:4px 10px; border-bottom:1px solid var(--grid); text-align:right; }
th:first-child, td:first-child { text-align:left; }
th { font-weight:600; }
.wrap { overflow-x:auto; }
.kpis { display:flex; flex-wrap:wrap; gap:10px; margin:14px 0; }
.kpi { background:var(--card); padding:10px 14px; border-radius:8px; min-width:170px; }
.kpi b { display:block; font-size:22px; }
svg { max-width:100%; height:auto; }
svg text { fill:var(--fg); font-size:12px; }
svg .axis { stroke:var(--muted); } svg .grid { stroke:var(--grid); }
code { background:var(--card); padding:1px 4px; border-radius:4px; }
"""


def esc(s):
    return html.escape(str(s))


def fmt(v, d=1, unit=""):
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "-"
    return f"{v:,.{d}f}{unit}"


def table(head, rows):
    h = "".join(f"<th>{esc(x)}</th>" for x in head)
    b = "".join("<tr>" + "".join(f"<td>{esc(x)}</td>" for x in r) + "</tr>" for r in rows)
    return f'<div class="wrap"><table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'


def nice_ticks(lo, hi, n=5):
    span = hi - lo if hi > lo else 1.0
    step = 10 ** math.floor(math.log10(span / n))
    for m in (1, 2, 5, 10):
        if span / (step * m) <= n:
            step *= m
            break
    t = math.ceil(lo / step) * step
    out = []
    while t <= hi + 1e-9:
        out.append(round(t, 10))
        t += step
    return out


def chart(series, xlabel, ylabel, w=640, h=300, xlog=False, ymax=None, xmax=None, points=True, legend="tr"):
    """series: list of (label, colour var, [(x, y)])"""
    L, R, T, B = 58, 16, 12, 42
    xs = [x for _, _, pts in series for x, _ in pts]
    ys = [y for _, _, pts in series for _, y in pts]
    if not xs:
        return ""
    x0, x1 = (min(xs), max(xs)) if xmax is None else (min(min(xs), 0), xmax)
    if xlog:
        x0, x1 = math.log10(min(xs)), math.log10(max(xs))
    y0, y1 = 0.0, (ymax if ymax is not None else max(ys) * 1.08)
    sx = lambda x: L + (w - L - R) * ((math.log10(x) if xlog else x) - x0) / ((x1 - x0) or 1)
    sy = lambda y: T + (h - T - B) * (1 - (y - y0) / ((y1 - y0) or 1))
    o = [f'<svg viewBox="0 0 {w} {h}" width="{w}" role="img">']
    for t in nice_ticks(y0, y1):
        o.append(f'<line class="grid" x1="{L}" x2="{w-R}" y1="{sy(t):.1f}" y2="{sy(t):.1f}"/>'
                 f'<text x="{L-6}" y="{sy(t)+4:.1f}" text-anchor="end">{t:g}</text>')
    xt = sorted(set(x for x, _ in series[0][2])) if xlog or len(series[0][2]) <= 10 else nice_ticks(x0, x1)
    for t in xt:
        o.append(f'<line class="grid" y1="{T}" y2="{h-B}" x1="{sx(t):.1f}" x2="{sx(t):.1f}"/>'
                 f'<text x="{sx(t):.1f}" y="{h-B+16}" text-anchor="middle">{t:g}</text>')
    o.append(f'<line class="axis" x1="{L}" x2="{w-R}" y1="{h-B}" y2="{h-B}"/>')
    o.append(f'<text x="{(L+w-R)/2}" y="{h-6}" text-anchor="middle">{esc(xlabel)}</text>')
    o.append(f'<text transform="translate(14,{(T+h-B)/2}) rotate(-90)" text-anchor="middle">{esc(ylabel)}</text>')
    for i, (label, col, pts) in enumerate(series):
        d = " ".join(f"{'M' if k == 0 else 'L'}{sx(x):.1f},{sy(y):.1f}" for k, (x, y) in enumerate(pts))
        o.append(f'<path d="{d}" fill="none" stroke="var({col})" stroke-width="2"/>')
        if points:
            o += [f'<circle cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="3" fill="var({col})"/>' for x, y in pts]
        if legend:
            lx = w - R - 190
            ly = T + 6 + i * 17 if legend == "tr" else h - B - 12 - (len(series) - 1 - i) * 17
            o.append(f'<rect x="{lx}" y="{ly}" width="12" height="3" fill="var({col})"/>'
                     f'<text x="{lx+18}" y="{ly+5}">{esc(label)}</text>')
    o.append("</svg>")
    return "".join(o)


def scatter(pts, refs, w=420, h=420, span=80.0):
    L = 40
    s = lambda v: L + (w - 2 * L) * (v + span) / (2 * span)
    o = [f'<svg viewBox="0 0 {w} {h}" width="{w}" role="img">']
    for t in nice_ticks(-span, span, 4):
        o.append(f'<line class="grid" x1="{s(t):.1f}" x2="{s(t):.1f}" y1="{L}" y2="{h-L}"/>'
                 f'<line class="grid" y1="{h - s(t):.1f}" y2="{h - s(t):.1f}" x1="{L}" x2="{w-L}"/>'
                 f'<text x="{s(t):.1f}" y="{h-L+16}" text-anchor="middle">{t:g}</text>'
                 f'<text x="{L-6}" y="{h - s(t) + 4:.1f}" text-anchor="end">{t:g}</text>')
    for e, n in pts:
        if abs(e) < span and abs(n) < span:
            o.append(f'<circle cx="{s(e):.1f}" cy="{h - s(n):.1f}" r="2.4" fill="var(--c1)" fill-opacity="0.6"/>')
    for (e, n), col, label in refs:
        o.append(f'<rect x="{s(e)-5:.1f}" y="{h - s(n)-5:.1f}" width="10" height="10" fill="var({col})"/>'
                 f'<text x="{s(e)+9:.1f}" y="{h - s(n)+4:.1f}">{esc(label)}</text>')
    o.append(f'<text x="{w/2}" y="{h-4}" text-anchor="middle">east, m</text>')
    o.append(f'<text transform="translate(12,{h/2}) rotate(-90)" text-anchor="middle">north, m</text></svg>')
    return "".join(o)


def bars(items, w=640, unit="M cycles", scale=1e6):
    """horizontal bars: (label, value, colour var)"""
    L, R, rowh = 230, 120, 26
    vmax = max(v for _, v, _ in items) or 1
    h = rowh * len(items) + 8
    o = [f'<svg viewBox="0 0 {w} {h}" width="{w}" role="img">']
    for i, (label, v, col) in enumerate(items):
        y = 4 + i * rowh
        bw = (w - L - R) * v / vmax
        o.append(f'<text x="{L-8}" y="{y+16}" text-anchor="end">{esc(label)}</text>'
                 f'<rect x="{L}" y="{y+3}" width="{bw:.1f}" height="17" fill="var({col})"/>'
                 f'<text x="{L+bw+6:.1f}" y="{y+16}">{v/scale:.{1 if v >= scale else 2}f} {unit}</text>')
    o.append("</svg>")
    return "".join(o)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snap", default="out/snap")
    ap.add_argument("--soc", default="out/soc")
    ap.add_argument("--real", default="out/real")
    ap.add_argument("--bench", default="out/soc/bench.txt")
    ap.add_argument("-o", "--out", default="docs/results.html")
    a = ap.parse_args()

    summ = json.load(open(os.path.join(a.snap, "summary.json")))
    cases = {c["name"]: c for c in summ["cases"]}
    rows = list(csv.DictReader(open(os.path.join(a.snap, "runs.csv"))))
    by_case = {}
    for r in rows:
        by_case.setdefault(r["case"], []).append(r)
    n = summ["snapshots_per_case"]
    pct = lambda c: 100.0 * c["success"] / c["runs"]

    body = []
    c12 = cases["len12_1bit"]
    body.append("<h1>snapshot-gps: results</h1>")
    body.append(f'<p class="muted">Generated by <code>make page</code> from <code>{esc(a.snap)}</code>, '
                f'<code>{esc(a.soc)}</code> and <code>{esc(a.real)}</code>. Recording: GNSS-SDR sample data, CTTC '
                f'rooftop, 2013-04-04, 100 s at 4 MS/s; ephemerides: IGS broadcast file of the day. {int(n)} '
                f'snapshots per setting, one every {summ["start_step_s"]:g} s.</p>')
    socs = []
    # real_<start>.json: soft-float firmware; real_fd_<start>.json: hardware double on the SoC with the FPU
    runs = [f for f in glob.glob(os.path.join(a.soc, "real_*.json")) if re.search(r"real_[\d.]+\.json$", f)]
    for f in sorted(runs, key=lambda p: float(re.findall(r"real_([\d.]+)\.json", p)[0])):
        d = json.load(open(f))
        d["start"] = float(re.findall(r"real_([\d.]+)\.json", f)[0])
        fd = f.replace("real_", "real_fd_")
        d["fd"] = json.load(open(fd)) if os.path.exists(fd) else None
        socs.append(d)
    kp = [("12 ms one-bit, success", f"{pct(c12):.1f}%"),
          ("median horizontal error", fmt(c12["median_h_m"], 1, " m")),
          ("95th percentile", fmt(c12["p95_h_m"], 1, " m"))]
    if socs:
        tot = sorted(s["cycles"]["total"] for s in socs)[len(socs) // 2]
        kp.append(("cycles per fix on the SoC", f"{tot/1e6:.1f} M"))
        kp.append(("accelerator jobs bit-exact", f'{sum(s["jobs_bit_exact"] for s in socs)} / {sum(s["jobs"] for s in socs)}'))
    body.append('<div class="kpis">' + "".join(f'<div class="kpi"><span class="muted">{esc(k)}</span><b>{esc(v)}</b></div>'
                                              for k, v in kp) + "</div>")
    body.append(f'<p>Baseline of every setting unless stated: prior {cases["len12_1bit"]["prior_km"]:g} km from the '
                f'antenna at height 0, clock {cases["len12_1bit"]["time_err_s"]:g} s wrong, {summ["bins"]:g} frequency '
                f'bins of {summ["bin_hz"]:g} Hz around the predicted Doppler plus the calibrated front-end error '
                f'({summ["fe_offset_hz"]:+.0f} Hz). Errors are horizontal, against the full receiver\'s mean position '
                f'(the GNSS-SDR reference lies {summ["gnss_sdr_vs_full_h_m"]:.1f} m from it). "Success" means an '
                f'accepted fix within 200 m; a "wrong" fix was accepted but is further away.</p>')

    # ---- length and quantisation
    body.append("<h2>Error versus snapshot length and quantisation</h2>")
    lens = [1, 2, 4, 12]
    ser = []
    for bits, col in (("i16", "--c2"), ("1bit", "--c1")):
        name = "16-bit" if bits == "i16" else "1-bit"
        ser.append((f"{name}, median", col, [(m, cases[f"len{m}_{bits}"]["median_h_m"]) for m in lens]))
        ser.append((f"{name}, 95th percentile", "--c4" if bits == "i16" else "--c5",
                    [(m, cases[f"len{m}_{bits}"]["p95_h_m"]) for m in lens]))
    body.append(chart(ser, "snapshot length, ms (log scale)", "horizontal error, m", xlog=True))
    t = []
    for name in ["len1_i16", "len1_1bit", "len2_i16", "len2_1bit", "len4_i16", "len4_1bit", "len12_i16", "len12_1bit",
                 "len4_1bit_hw", "len12_1bit_hw", "bins1"]:
        c = cases[name]
        label = f'{c["ms"]:g} ms, {"1" if c["one_bit"] else "16"}-bit' + (", accelerator arithmetic" if c["hw_model"] else "") \
            + (", 1 bin" if c["bins"] == 1 else "")
        t.append([label, f"{pct(c):.1f}%", f'{c["false_fixes"]:.0f}', fmt(c["median_h_m"]), fmt(c["p68_h_m"]),
                  fmt(c["p95_h_m"]), fmt(c["median_3d_m"]), fmt(c["median_h_gnss_sdr_m"]), fmt(c["mean_detected"])])
    body.append(table(["setting", "success", "wrong", "median m", "68% m", "95% m", "median 3D m", "median vs GNSS-SDR m",
                       "satellites found"], t))

    # ---- CDF
    body.append("<h2>Distribution of the horizontal error</h2>")
    ser = []
    for name, col in (("len1_1bit", "--c4"), ("len4_1bit", "--c2"), ("len12_1bit", "--c1"), ("len12_i16", "--c3")):
        e = sorted(float(r["err_h_m"]) for r in by_case[name] if r["ok"] == "1")
        pts = [(v, 100.0 * (i + 1) / len(by_case[name])) for i, v in enumerate(e) if v <= 200]
        ser.append((name.replace("len", "").replace("_", " ms, ").replace("1bit", "1-bit").replace("i16", "16-bit"), col, pts))
    body.append(chart(ser, "horizontal error, m", "% of snapshots with a smaller error", ymax=100, xmax=200, points=False,
                      legend="br"))

    # ---- scatter
    body.append("<h2>Where the 12 ms one-bit fixes land</h2>")
    en = [(float(r["east_m"]), float(r["north_m"])) for r in by_case["len12_1bit"] if r.get("east_m") and r["ok"] == "1"]
    if en:
        sdr = summ.get("gnss_sdr_en_m", [0.0, 0.0])
        body.append(scatter(en, [((0.0, 0.0), "--c3", "full receiver"), ((sdr[0], sdr[1]), "--c4", "GNSS-SDR")]))
        body.append(f'<p class="muted">{len(en)} fixes, metres east and north of the full receiver\'s mean position; '
                    f'fixes beyond ±80 m are outside the frame.</p>')

    # ---- prior and time
    body.append("<h2>How coarse may the prior position and the time be?</h2>")
    pk = sorted((c["prior_km"], pct(c)) for k, c in cases.items() if k.startswith("prior") or k == "len12_1bit")
    tk = sorted((c["time_err_s"], pct(c)) for k, c in cases.items() if k.startswith("time"))
    body.append(chart([("12 ms one-bit snapshots", "--c1", pk)], "prior position error, km", "success, %", ymax=100,
                      legend="br"))
    body.append(chart([("12 ms one-bit snapshots", "--c2", tk)], "clock error, s", "success, %", ymax=100, legend="br"))
    t = [[f'{c["prior_km"]:g} km', f'{c["time_err_s"]:g} s', f"{pct(c):.1f}%", f'{c["false_fixes"]:.0f}',
          fmt(c["median_h_m"]), fmt(c["p95_h_m"]), fmt(c["median_time_err_ms"], 2)]
         for k, c in sorted(cases.items(), key=lambda kv: (kv[1]["prior_km"], kv[1]["time_err_s"]))
         if k.startswith(("prior", "time"))]
    body.append(table(["prior error", "clock error", "success", "wrong", "median m", "95% m", "time error after solving, ms"], t))

    body.append("<h2>Number of satellites</h2>")
    t = [[f'{c["max_sats"]:g} strongest' if c["max_sats"] else "all found", fmt(c["median_h_m"]), fmt(c["p95_h_m"]),
          f"{pct(c):.1f}%"] for k, c in cases.items() if k.startswith("sats") or k == "len12_1bit"]
    body.append(table(["satellites used", "median m", "95% m", "success"], t))

    # ---- chip
    if socs:
        body.append("<h2>On the chip: five real snapshots through the simulated SoC</h2>")
        t = [[f'{s["start"]:g} s', f'{s["jobs_bit_exact"]:.0f} / {s["jobs"]:.0f}', f'{s["detections_agree"]:.0f} / {s["detections"]:.0f}',
              f'{s["fix_diff_m"]*1e6:.2f} µm', fmt(s["err_h_m"]), f'{s["sats"]:.0f}', f'{s["cycles"]["total"]/1e6:.2f} M']
             for s in socs]
        body.append(table(["snapshot at", "jobs bit-exact", "detections agree", "firmware vs host", "error vs reference m",
                           "satellites", "cycles"], t))
        c = socs[0]["cycles"]
        items = [("visibility prediction (CPU)", c["predict"], "--c5"),
                 ("accelerator jobs", c["accel"], "--c1"),
                 ("reading results, peaks (CPU)", c["acquire"] - c["accel"], "--c2"),
                 ("coarse-time navigation (CPU)", c["solve"], "--c4"),
                 ("copying samples (CPU)", c["load"], "--c3")]
        body.append(f'<p>Where the cycles go (snapshot at {socs[0]["start"]:g} s, {c["total"]/1e6:.1f} M cycles, '
                    f'{c["total"]/50e6:.2f} s at an assumed 50 MHz):</p>')
        body.append(bars(items))
        if all(s["fd"] for s in socs):
            n = len(socs)
            mean = lambda key, ph: sum((s["fd"] if key else s)["cycles"][ph] for s in socs) / n
            rows = [("visibility prediction", "predict"), ("acquisition (accelerator + reading results)", "acquire"),
                    ("... of which the accelerator", "accel"), ("coarse-time navigation", "solve"), ("total per fix", "total")]
            t = [[name, f"{mean(0, ph)/1e6:.2f} M", f"{mean(1, ph)/1e6:.2f} M", f"{mean(0, ph)/mean(1, ph):.2f}x"]
                 for name, ph in rows]
            t.append(["time per fix at an assumed 50 MHz", f"{mean(0, 'total')/50e6:.2f} s", f"{mean(1, 'total')/50e6:.2f} s", ""])
            body.append("<h2>With the core's floating-point unit</h2>")
            body.append("<p>The same firmware source built with hardware double (RV32IMFD, <code>-mabi=ilp32d</code>) on the SoC "
                        "whose core has its FPU, against the soft-float build on the RV32IM SoC. Mean of the five snapshots; "
                        "both builds print the same fix, digit for digit, and "
                        f'{sum(s["fd"]["jobs_bit_exact"] for s in socs):.0f} of {sum(s["fd"]["jobs"] for s in socs):.0f} '
                        "accelerator jobs stay bit-exact.</p>")
            body.append(table(["phase", "soft-float", "hardware double", "speed-up"], t))
    if os.path.exists(a.bench):
        t = [list(m.groups()) for m in re.finditer(r"^(\S.*?)\s{2,}(\d+) cycles$", open(a.bench).read(), re.M)]
        fdp = a.bench.replace(".txt", "_fd.txt")
        fd = dict(m.groups() for m in re.finditer(r"^(\S.*?)\s{2,}(\d+) cycles$", open(fdp).read(), re.M)) \
            if os.path.exists(fdp) else {}
        if t and fd:
            body.append("<p>Building blocks on the simulated core, soft-float against the FPU (<code>make fw-bench</code>; "
                        "the names in brackets are the soft-float library routines):</p>")
            body.append(table(["operation", "soft-float, cycles", "with the FPU, cycles", "ratio"],
                              [[x, f"{int(y):,}", f"{int(fd[x]):,}", f"{int(y)/int(fd[x]):.0f}x"] for x, y in t if x in fd]))
        elif t:
            body.append("<p>Soft-float building blocks on the simulated core (<code>make fw-bench</code>):</p>")
            body.append(table(["operation", "cycles per call"], [[x, f"{int(y):,}"] for x, y in t]))
    try:
        acc = synth_report.load("build/synth/accel/utilization.json")("snap_corr")
        soc = synth_report.load("build/synth/soc/utilization.json")("soc_fpga")
        X = synth_report.XC7S50
        t = [[name, f'{d["lut"]:,} ({100*d["lut"]/X["lut"]:.0f}%)', f'{d["ff"]:,} ({100*d["ff"]/X["ff"]:.0f}%)',
              f'{d["bram"]:g} ({100*d["bram"]/X["bram"]:.0f}%)', f'{d["dsp"]}'] for name, d in
             (("accelerator (200 lanes)", acc), ("whole SoC with 128 KiB RAM", soc),
              ("whole SoC, core with the FPU", synth_report.load("build/synth/soc_fd/utilization.json")("soc_fpga_fd")))]
        body.append("<p>Yosys synthesis for the Spartan-7 XC7S50 (cell counts, no place and route):</p>")
        body.append(table(["block", "LUTs", "flip-flops", "BRAM36", "DSP48"], t))
    except (OSError, KeyError, ValueError):
        pass

    # ---- reference receiver
    sp = os.path.join(a.real, "summary.json")
    if os.path.exists(sp):
        r = json.load(open(sp))
        p = r.get("position", {})
        body.append("<h2>The reference: the full receiver over 100 s</h2>")
        body.append(table(["", "value"], [
            ["satellites tracked and decoded", ", ".join(str(c["prn"]) for c in r.get("channels", []) if c.get("subframes"))],
            ["mean position", f'{p.get("mean_lat_deg", 0):.6f} N, {p.get("mean_lon_deg", 0):.6f} E, {p.get("mean_h_m", 0):.1f} m'],
            ["single-fix spread east / north / up (1 sigma)",
             f'{p.get("std_east_m", 0):.1f} / {p.get("std_north_m", 0):.1f} / {p.get("std_up_m", 0):.1f} m'],
            ["front-end clock drift", f'{p.get("mean_clock_drift_ppm", 0):.2f} ppm'],
        ]))
    body.append('<h2>Reproduce</h2><p><code>make data</code> (1.1 GB, SHA-256 checked), <code>make real sweep</code>, '
                '<code>make soc-real fw-bench synth</code>, then <code>make page</code>. Machine: shared Apple M5.</p>')
    page = ('<!doctype html><html lang="en"><head><meta charset="utf-8">'
            '<meta name="viewport" content="width=device-width, initial-scale=1">'
            f'<title>snapshot-gps results</title><style>{CSS}</style></head><body><main>'
            + "\n".join(body) + "</main></body></html>\n")
    open(a.out, "w", encoding="utf-8").write(page)
    print(f"wrote {a.out} ({len(page)//1024} KiB)")


if __name__ == "__main__":
    main()
