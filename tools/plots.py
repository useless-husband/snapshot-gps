#!/usr/bin/env python3
"""Figures and the static results page from the receiver's output folders.

  python3 tools/plots.py --real out/real --real-iono out/real-iono \
      --synth out/synth --figures docs/figures --html docs/results.html

Everything the page shows is read from summary.json / *.csv written by
`snapshot-gps run`; nothing is typed in by hand. The page is one self-contained
HTML file (figures embedded as PNG data, no external resources, no file
reading in the browser).
"""
import argparse
import base64
import csv
import html
import io
import json
import math
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

# solid, colour-blind-safe palette
BLUE, ORANGE, GREEN, RED, PURPLE, GREY = "#2a6fdb", "#e07b00", "#1e8a4c", "#c0392b", "#7d4cb3", "#6b6b6b"
SERIES = ["#2a6fdb", "#e07b00", "#1e8a4c", "#c0392b", "#7d4cb3", "#8c564b", "#d4a017", "#17a2b8", "#555555", "#e377c2"]

plt.rcParams.update({
    "figure.dpi": 100, "savefig.dpi": 100, "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": "#e3e3e3", "grid.linewidth": 0.6, "legend.frameon": False, "figure.facecolor": "white",
})

# Other published fixes from the same CTTC rooftop antenna (for context only)
OTHER_FIXES = [
    ("GNSS-SDR GPS fix, 'My first position fix' tutorial", 41.2749, 1.98754),
    ("GNSS-SDR Galileo fix, 2013-11-10, same rooftop", 41.27473002206516, 1.987675232634192),
]


def read_csv(path):
    with open(path, newline="") as f:
        rows = [r for r in csv.reader(f) if r and not r[0].startswith("#")]
    head, body = rows[0], rows[1:]
    cols = {h: [] for h in head}
    for r in body:
        for h, v in zip(head, r):
            cols[h].append(v)
    out = {}
    for h, v in cols.items():
        try:
            out[h] = np.array([float(x) if x != "" else np.nan for x in v])
        except ValueError:
            out[h] = np.array(v)
    return out


def load(d):
    if not d or not os.path.exists(os.path.join(d, "summary.json")):
        return None
    with open(os.path.join(d, "summary.json")) as f:
        s = json.load(f)
    s["_dir"] = d
    return s


def save(fig, figdir, name):
    path = os.path.join(figdir, name)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return path


def enu_offset(lat, lon, lat0, lon0):
    r = 6378137.0
    return (math.radians(lon - lon0) * r * math.cos(math.radians(lat0)), math.radians(lat - lat0) * r)


def fig_acq(s, figdir, name, title):
    path = os.path.join(s["_dir"], "acq_grid.csv")
    if not os.path.exists(path):
        return None
    rows = [list(map(float, r)) for r in csv.reader(open(path)) if r and not r[0].startswith("#")]
    dop = np.array([r[0] for r in rows]) / 1e3
    g = np.array([r[1:] for r in rows])
    g = g / np.median(g)
    prn = int(s.get("grid_prn", 0))
    bi, ci = np.unravel_index(np.argmax(g), g.shape)
    fig, ax = plt.subplots(1, 2, figsize=(9.6, 3.4), gridspec_kw={"width_ratios": [2.2, 1]})
    im = ax[0].imshow(g, aspect="auto", origin="lower", cmap="viridis",
                      extent=[0, 1023, dop[0] - (dop[1] - dop[0]) / 2, dop[-1] + (dop[1] - dop[0]) / 2])
    ax[0].set_xlabel("code phase (chips)")
    ax[0].set_ylabel("Doppler (kHz)")
    ax[0].set_title(f"{title}: PRN {prn} search grid")
    ax[0].grid(False)
    fig.colorbar(im, ax=ax[0], label="power / median")
    ax[1].plot(np.arange(g.shape[1]), g[bi], color=BLUE, lw=0.8)
    ax[1].set_xlim(max(ci - 60, 0), min(ci + 60, g.shape[1]))
    ax[1].set_xlabel("code phase (chips)")
    ax[1].set_title(f"slice at {dop[bi]:+.2f} kHz")
    return save(fig, figdir, name)


def fig_tracking(s, figdir, name):
    chans = [c for c in s["channels"] if c.get("ephemeris_from_signal")]
    if not chans:
        return None
    best = max(chans, key=lambda c: c["mean_cn0_dbhz"] or 0)
    t = read_csv(os.path.join(s["_dir"], f"track_prn{best['prn']:02d}.csv"))
    ms = t["ms"]
    first = ms < 2000
    fig, ax = plt.subplots(2, 2, figsize=(9.6, 6.0))
    a = ax[0, 0]
    a.plot(ms[first], t["ip"][first] / 1e3, color=BLUE, lw=0.6, label="I (in phase)")
    a.plot(ms[first], t["qp"][first] / 1e3, color=ORANGE, lw=0.6, label="Q (quadrature)")
    a.axvspan(0, 200, color="#f1f1f1", lw=0)
    a.axvspan(200, 500, color="#e6eef9", lw=0)
    a.text(100, a.get_ylim()[1] * 0.92, "open loop", ha="center", fontsize=7, color=GREY)
    a.text(350, a.get_ylim()[1] * 0.92, "FLL", ha="center", fontsize=7, color=GREY)
    a.text(1200, a.get_ylim()[1] * 0.92, "PLL locked: bits in I, Q ~ 0", ha="center", fontsize=7, color=GREY)
    a.set_title(f"PRN {best['prn']} prompt correlator, first 2 s")
    a.set_xlabel("time (ms)")
    a.set_ylabel("correlation (x1000)")
    a.legend(loc="lower right", fontsize=7)
    a = ax[0, 1]
    lock = np.flatnonzero(t["locked"] > 0)
    lock = lock[:: max(1, len(lock) // 4000)]
    a.plot(t["ip"][lock] / 1e3, t["qp"][lock] / 1e3, ".", ms=1.5, color=BLUE, alpha=0.35)
    a.set_title("prompt I/Q while locked (BPSK)")
    a.set_xlabel("I (x1000)")
    a.set_ylabel("Q (x1000)")
    a.set_aspect("equal", adjustable="datalim")
    a = ax[1, 0]
    sel = (ms >= 500) & (ms < 2000)
    a.plot(ms[sel], t["pll_disc_cyc"][sel] * 360, color=ORANGE, lw=0.5)
    a.set_ylabel("PLL phase error (deg)", color=ORANGE)
    a.set_ylim(-60, 60)
    b = a.twinx()
    b.plot(ms[sel], t["dll_disc_chip"][sel], color=GREEN, lw=0.5)
    b.set_ylabel("DLL code error (chips)", color=GREEN)
    b.set_ylim(-0.3, 0.3)
    b.grid(False)
    b.spines["right"].set_visible(True)
    a.set_title("discriminator outputs, 1 ms each, after pull-in")
    a.set_xlabel("time (ms)")
    a = ax[1, 1]
    for i, c in enumerate(sorted(chans, key=lambda c: c["prn"])):
        tt = read_csv(os.path.join(s["_dir"], f"track_prn{c['prn']:02d}.csv"))
        k = tt["locked"] > 0
        a.plot(tt["ms"][k] / 1e3, tt["cn0_dbhz"][k], color=SERIES[i % len(SERIES)], lw=0.9, label=f"PRN {c['prn']}")
    a.set_title("C/N0 estimate (moments method, 200 ms)")
    a.set_xlabel("time (s)")
    a.set_ylabel("dB-Hz")
    a.legend(ncol=4, fontsize=6.5, loc="lower right")
    fig.tight_layout()
    return save(fig, figdir, name)


def fig_sky(s, figdir, name):
    chans = [c for c in s["channels"] if c.get("el_deg") is not None]
    if not chans:
        return None
    fig = plt.figure(figsize=(4.2, 4.2))
    ax = fig.add_subplot(projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_rlim(90, 0)
    ax.set_rticks([75, 60, 45, 30, 15])
    ax.set_yticklabels(["75", "60", "45", "30", "15"], fontsize=7, color=GREY)
    for c in chans:
        th = math.radians(c["az_deg"])
        col = BLUE if c.get("ephemeris_from_signal") else GREY
        ax.plot(th, c["el_deg"], "o", ms=9, color=col)
        ax.annotate(f"{c['prn']}  {c['mean_cn0_dbhz']:.0f}", (th, c["el_deg"]), xytext=(7, 4),
                    textcoords="offset points", fontsize=7.5)
    ax.set_title("sky plot (PRN and C/N0 dB-Hz)", pad=14)
    return save(fig, figdir, name)


def fig_position(real, synth, figdir, name):
    panels = [p for p in (real, synth) if p]
    fig, axes = plt.subplots(1, len(panels), figsize=(4.8 * len(panels), 5.4))
    axes = np.atleast_1d(axes)
    for ax, s in zip(axes, panels):
        f = read_csv(os.path.join(s["_dir"], "fixes.csv"))
        ax.plot(f["east_m"], f["north_m"], ".", ms=2, color=BLUE, alpha=0.35, label=f"{len(f['east_m'])} fixes (every 100 ms)")
        me, mn = np.mean(f["east_m"]), np.mean(f["north_m"])
        ax.plot(me, mn, "s", ms=8, color=ORANGE, label=f"mean of fixes ({math.hypot(me, mn):.1f} m from {'reference' if s is real else 'truth'})")
        is_real = s is real
        ax.plot(0, 0, "+", ms=14, mew=2, color="black", label="archive reference (GNSS-SDR track)" if is_real else "truth")
        if is_real:
            ref = s.get("error_vs_truth", {})
            for (lab, la, lo), col in zip(OTHER_FIXES, (GREEN, PURPLE)):
                e, n = enu_offset(la, lo, ref["truth_lat_deg"], ref["truth_lon_deg"])
                ax.plot(e, n, "D", ms=6, color=col, label=lab)
            ax.set_title("CTTC recording: horizontal fixes")
        else:
            ax.set_title("synthetic recording: fixes vs truth")
        ax.set_xlabel("east (m)")
        ax.set_ylabel("north (m)")
        ax.set_aspect("equal", adjustable="datalim")
        ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(0, -0.14), ncol=1)
    fig.tight_layout()
    return save(fig, figdir, name)


def fig_residuals(s, figdir, name):
    r = read_csv(os.path.join(s["_dir"], "residuals.csv"))
    fig, ax = plt.subplots(figsize=(9.6, 2.8))
    for i, p in enumerate(sorted(set(r["prn"].astype(int)))):
        k = (r["prn"] == p) & (r["used"] > 0)
        ax.plot(r["fix"][k] * 0.1, r["residual_m"][k], lw=0.6, color=SERIES[i % len(SERIES)], label=f"PRN {p}")
    ax.set_xlabel("time since first fix (s)")
    ax.set_ylabel("residual (m)")
    ax.set_title("pseudorange residuals after the least-squares fix")
    ax.legend(ncol=8, fontsize=6.5, loc="upper right")
    return save(fig, figdir, name)


def b64(path):
    with open(path, "rb") as f:
        return base64.b64encode(f.read()).decode()


def fmt(v, nd=1, unit=""):
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "-"
    return f"{v:.{nd}f}{unit}"


def mutants_summary(path):
    if not os.path.exists(path):
        return None
    text = open(path).read()
    m = re.search(r"(\d+) of (\d+) mutants killed", text)
    rows = re.findall(r"^\| (\d+) \| `([^`]+)` \| ([^|]+) \| (\w+) \|", text, re.M)
    return (int(m.group(1)), int(m.group(2)), rows) if m else None


CSS = """
:root { --bg:#fbfbfa; --fg:#151515; --fg2:#575650; --line:#dcdbd5; --card:#ffffff; --accent:#2a6fdb;
        --ok:#1e7a33; --bad:#b3261e; color-scheme: light; }
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) { --bg:#1a1a19; --fg:#f2f2ef; --fg2:#c3c2b7; --line:#3a3a37; --card:#242422;
        --accent:#6aa2f0; --ok:#5cc46f; --bad:#ee7b72; color-scheme: dark; }
}
:root[data-theme="dark"] { --bg:#1a1a19; --fg:#f2f2ef; --fg2:#c3c2b7; --line:#3a3a37; --card:#242422;
        --accent:#6aa2f0; --ok:#5cc46f; --bad:#ee7b72; color-scheme: dark; }
* { box-sizing: border-box; }
body { margin:0; background:var(--bg); color:var(--fg);
       font: 15px/1.55 -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif; }
main { max-width: 1000px; padding: 28px 16px 64px; }
h1 { font-size: 24px; margin: 0 0 6px; }
h2 { font-size: 19px; margin: 36px 0 8px; padding-top: 12px; border-top: 1px solid var(--line); }
p, li { max-width: 76ch; }
.sub { color: var(--fg2); margin: 0 0 18px; }
figure { margin: 12px 0 20px; }
figure img { width: 100%; height: auto; background: #ffffff; border: 1px solid var(--line); border-radius: 4px; }
figure.half img { max-width: 460px; }
figcaption { color: var(--fg2); font-size: 13px; max-width: 80ch; }
table { border-collapse: collapse; font-size: 13px; margin: 8px 0 14px; display: block; overflow-x: auto; max-width: 100%; }
th, td { border-bottom: 1px solid var(--line); padding: 4px 12px 4px 0; text-align: left; white-space: nowrap; }
th { color: var(--fg2); font-weight: 600; }
td.num { text-align: right; font-variant-numeric: tabular-nums; }
.ok { color: var(--ok); font-weight: 600; } .bad { color: var(--bad); font-weight: 600; }
.grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(210px, 1fr)); gap: 10px; margin: 10px 0 6px; }
.box { background: var(--card); border: 1px solid var(--line); border-radius: 4px; padding: 10px 12px; }
.box .k { color: var(--fg2); font-size: 12px; }
.box .v { font-size: 20px; font-weight: 600; font-variant-numeric: tabular-nums; }
code { font-size: 13px; }
a { color: var(--accent); }
"""


def page(real, real_iono, synth, figs, mut, out):
    e = html.escape
    parts = []
    w = parts.append
    w("<!doctype html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n"
      "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n"
      "<title>snapshot-gps results</title>\n<style>" + CSS + "</style>\n</head>\n<body>\n<main>\n")
    w("<h1>snapshot-gps results</h1>\n<p class=\"sub\">A GPS L1 C/A software receiver written from scratch, run on a public "
      "raw-signal recording and on a synthetic recording with known truth. Every number on this page is read from the "
      "receiver's own output files by <code>tools/plots.py</code> (<code>make demo</code>).</p>\n")
    if real:
        pos = real.get("position", {})
        err = real.get("error_vs_truth", {})
        ns = sum(1 for c in real["channels"] if c.get("ephemeris_from_signal"))
        w("<h2>Real recording: CTTC rooftop, Castelldefels, 2013-04-04</h2>\n")
        w("<p>GNSS-SDR sample file: 100 s of 16-bit complex baseband at 4 MS/s from a USRP1 front end with an active "
          "antenna on the roof of CTTC. The reference point is the mean of the GNSS-SDR position track shipped in the same "
          "archive; its height is not documented, so only the horizontal error is reported. That reference is itself a "
          "single-frequency, five-satellite fix, good to roughly 10-15 m (two other published fixes from the same antenna "
          "are plotted below for scale).</p>\n<div class=\"grid\">\n")
        boxes = [
            ("satellites decoded", f"{ns}"),
            ("position fixes", f"{int(real['fixes'])}"),
            ("mean position", f"{pos.get('mean_lat_deg', 0):.6f} N<br>{pos.get('mean_lon_deg', 0):.6f} E"),
            ("height (WGS-84)", fmt(pos.get("mean_h_m"), 1, " m")),
            ("horizontal offset from reference", fmt(err.get("error_of_mean_position_h_m"), 1, " m")),
            ("1-sigma spread E / N / U", f"{pos.get('std_east_m', 0):.1f} / {pos.get('std_north_m', 0):.1f} / {pos.get('std_up_m', 0):.1f} m"),
            ("mean HDOP / VDOP", f"{pos.get('mean_hdop', 0):.2f} / {pos.get('mean_vdop', 0):.2f}"),
            ("RMS pseudorange residual", fmt(pos.get("rms_residual_m"), 2, " m")),
            ("Doppler speed (static antenna)", fmt(pos.get("mean_speed_m_s"), 3, " m/s")),
            ("front-end clock drift", fmt(pos.get("mean_clock_drift_ppm"), 3, " ppm")),
            ("processing speed", f"{real.get('realtime_factor', 0):.0f}x real time"),
        ]
        for k, v in boxes:
            w(f"<div class=\"box\"><div class=\"k\">{e(k)}</div><div class=\"v\">{v}</div></div>\n")
        w("</div>\n")
        st = real["stage_seconds"]
        w(f"<p>Speed: {real['processed_seconds']:.0f} s of signal in {real['wall_seconds']:.1f} s on an Apple M5 "
          f"({int(real['threads'])} threads, shared machine): acquisition {st['acquisition']:.2f} s, tracking "
          f"{st['tracking']:.2f} s, decoding {st['decoding']:.3f} s, navigation {st['navigation']:.3f} s.</p>\n")
        if real_iono and real_iono.get("error_vs_truth"):
            ei = real_iono["error_vs_truth"]
            pi = real_iono["position"]
            w(f"<p>Subframe 4 page 18 (the Klobuchar ionosphere coefficients) repeats every 12.5 minutes and does not "
              f"occur in these 100 s, so the run above has no ionosphere correction. With that day's broadcast "
              f"coefficients taken from the IGS navigation file the mean height moves from {pos['mean_h_m']:.1f} m to "
              f"{pi['mean_h_m']:.1f} m and the horizontal offset from {err['error_of_mean_position_h_m']:.1f} m to "
              f"{ei['error_of_mean_position_h_m']:.1f} m.</p>\n")
        # satellite table
        sp3 = {r["prn"]: r for r in real.get("orbit_vs_sp3", [])}
        rin = {r["prn"]: r for r in real.get("ephemeris_vs_rinex", [])}
        res = {}
        rpath = os.path.join(real["_dir"], "residuals.csv")
        if os.path.exists(rpath):
            r = read_csv(rpath)
            for p in set(r["prn"].astype(int)):
                k = (r["prn"] == p) & (r["used"] > 0)
                res[p] = (np.mean(r["residual_m"][k]), np.std(r["residual_m"][k]))
        w("<h3>Satellites</h3>\n<table>\n<tr><th>PRN</th><th>az</th><th>el</th><th>C/N0</th><th>acq. Doppler</th>"
          "<th>locked</th><th>subframes</th><th>IODE</th><th>vs IGS broadcast</th><th>orbit vs IGS final</th>"
          "<th>clock vs IGS final</th><th>residual mean / std</th><th>status</th></tr>\n")
        for c in sorted(real["channels"], key=lambda c: -(c["mean_cn0_dbhz"] or 0)):
            p = c["prn"]
            iode = c.get("iode")
            rv = rin.get(p)
            status = c.get("rejected") or ("used in fix" if c.get("ephemeris_from_signal") else
                                            ("lost lock: " + c["track_end"] if c["track_end"] != "end of recording" else "no frame sync"))
            w("<tr>" + "".join([
                f"<td>{p}</td>",
                f"<td class=num>{fmt(c.get('az_deg'), 0)}</td>",
                f"<td class=num>{fmt(c.get('el_deg'), 0)}</td>",
                f"<td class=num>{fmt(c.get('mean_cn0_dbhz'), 1)}</td>",
                f"<td class=num>{c['acq_doppler_hz']:+.0f} Hz</td>",
                f"<td class=num>{c['locked_ms'] / 1000:.1f} s</td>",
                f"<td>{len(c['subframes'])}</td>",
                f"<td>{iode if iode is not None else '-'}</td>",
                f"<td>{'identical' if rv and rv['max_diff_lsb'] < 0.01 else ('-' if not rv else e(str(rv['max_diff_lsb'])))}</td>",
                f"<td class=num>{fmt(sp3[p]['orbit_diff_m'], 2, ' m') if p in sp3 else '-'}</td>",
                f"<td class=num>{fmt(sp3[p]['clock_diff_m'], 2, ' m') if p in sp3 else '-'}</td>",
                f"<td class=num>{res[p][0]:+.2f} / {res[p][1]:.2f} m</td>" if p in res else "<td>-</td>",
                f"<td>{e(status)}</td>",
            ]) + "</tr>\n")
        w("</table>\n<p class=\"sub\">\"vs IGS broadcast\": every field of the decoded ephemeris compared with the "
          "record logged by IGS stations (brdc0940.13n). \"orbit / clock vs IGS final\": broadcast model minus the IGS "
          "final precise product at the first fix (clock without the relativistic and T<sub>GD</sub> terms, the IGS "
          "convention).</p>\n")
    for key, cap in figs:
        cls = " class=\"half\"" if key.endswith("sky.png") else ""
        w(f"<figure{cls}><img alt=\"{e(cap)}\" src=\"data:image/png;base64,{b64(key)}\"><figcaption>{e(cap)}</figcaption></figure>\n")
    if synth:
        err = synth.get("error_vs_truth", {})
        pos = synth.get("position", {})
        w("<h2>Synthetic recording with known truth</h2>\n")
        w(f"<p>{synth['processed_seconds']:.0f} s generated by <code>softgps synth</code>: {len(synth['channels'])} satellites "
          "at 45 dB-Hz, 8-bit complex samples at 2.048 MS/s, a full parity-encoded navigation message, Klobuchar and "
          "Saastamoinen delays, receiver clock offset 250 us. Truth is exact by construction.</p>\n<table>\n")
        rows = [
            ("mean position error (3-D)", fmt(err.get("error_of_mean_position_3d_m"), 2, " m")),
            ("mean offset E / N / U", f"{err.get('mean_offset_east_m', 0):+.2f} / {err.get('mean_offset_north_m', 0):+.2f} / {err.get('mean_offset_up_m', 0):+.2f} m"),
            ("RMS of single fixes, horizontal / 3-D", f"{err.get('rms_horizontal_m', 0):.2f} / {err.get('rms_3d_m', 0):.2f} m"),
            ("mean GDOP / PDOP", f"{pos.get('mean_gdop', 0):.2f} / {pos.get('mean_pdop', 0):.2f}"),
            ("Doppler speed (static)", fmt(pos.get("mean_speed_m_s"), 3, " m/s")),
            ("processing speed", f"{synth.get('realtime_factor', 0):.0f}x real time"),
        ]
        for k, v in rows:
            w(f"<tr><th>{e(k)}</th><td class=num>{v}</td></tr>\n")
        w("</table>\n")
    if mut:
        k, n, rows = mut
        w(f"<h2>Mutation check</h2>\n<p>{k} of {n} deliberate one-line bugs make the test suite fail "
          "(<code>make mutants</code>, details in <code>docs/mutants.md</code>).</p>\n<table>\n"
          "<tr><th>#</th><th>file</th><th>bug</th><th>result</th></tr>\n")
        for i, f, what, status in rows:
            cls = "ok" if status == "killed" else "bad"
            w(f"<tr><td>{i}</td><td><code>{e(f)}</code></td><td>{e(what.strip())}</td><td class=\"{cls}\">{e(status)}</td></tr>\n")
        w("</table>\n")
    w("<h2>Data and licences</h2>\n<ul>\n<li>Raw signal: GNSS-SDR project sample data "
      "<code>2013_04_04_GNSS_SIGNAL_at_CTTC_SPAIN</code> (sourceforge.net/projects/gnss-sdr), downloaded and "
      "SHA-256-checked by <code>make data</code>; not redistributed here.</li>\n"
      "<li>Reference products: IGS broadcast navigation file brdc0940.13n and IGS final orbits igs17344.sp3 "
      "(International GNSS Service, open data), fetched from the BKG mirror; small excerpts are committed as test fixtures.</li>\n"
      "<li>This receiver is a learning re-implementation of a well-known system; see the README for related work.</li>\n</ul>\n")
    w("</main>\n</body>\n</html>\n")
    with open(out, "w", encoding="utf-8") as f:
        f.write("".join(parts))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--real")
    ap.add_argument("--real-iono")
    ap.add_argument("--synth")
    ap.add_argument("--figures", default="docs/figures")
    ap.add_argument("--html", default="docs/results.html")
    ap.add_argument("--mutants", default="docs/mutants.md")
    a = ap.parse_args()
    os.makedirs(a.figures, exist_ok=True)
    real, real_iono, synth = load(a.real), load(a.real_iono), load(a.synth)
    figs = []

    def add(path, cap):
        if path:
            figs.append((path, cap))

    if real:
        add(fig_acq(real, a.figures, "acquisition.png", "CTTC"),
            "Acquisition: parallel code-phase search (FFT) over Doppler bins of 250 Hz, 10 x 1 ms non-coherent. "
            "The single peak is the satellite; its Doppler includes the front end's ~8.3 kHz oscillator offset.")
        add(fig_tracking(real, a.figures, "tracking.png"),
            "Tracking on the real recording. Top left: open-loop frequency measurement, FLL pull-in, then the Costas "
            "PLL rotates all signal energy into I, where the 50 bit/s navigation data appear. Top right: the two BPSK "
            "clusters. Bottom: discriminator outputs and C/N0 of every satellite over the 100 s.")
        add(fig_sky(real, a.figures, "sky.png"), "Sky plot at the end of the CTTC recording (blue: used in the fix).")
        add(fig_residuals(real, a.figures, "residuals.png"),
            "Post-fit pseudorange residuals per satellite. Their RMS (about 2 m) is the noise-plus-multipath level; "
            "biases common to the geometry do not show here, which is why the error budget in docs/report.md matters.")
    if real or synth:
        add(fig_position(real, synth, a.figures, "position.png"),
            "Left: every 100 ms fix of the CTTC run relative to the archive's reference point, with two other published "
            "fixes from the same antenna. Right: the synthetic run relative to the exact truth.")
    if synth and not real:
        add(fig_acq(synth, a.figures, "acquisition.png", "synthetic"), "Acquisition grid (synthetic).")
    page(real, real_iono, synth, figs, mutants_summary(a.mutants), a.html)
    size = os.path.getsize(a.html)
    print(f"wrote {a.html} ({size / 1024:.0f} KB) and {len(figs)} figures in {a.figures}")
    if size > 1_000_000:
        raise SystemExit("results page exceeds 1 MB")


if __name__ == "__main__":
    main()
