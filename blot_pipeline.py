#!/usr/bin/env python3
"""
blot_pipeline.py  -  Western blot densitometry to Prism-ready Excel and plots.

QUICK START (on your own computer, no coding needed)
  1. Put this one file and your PowerPoint in the same folder.
  2. Open a terminal / Command Prompt in that folder.
  3. One-time install of the libraries it uses:
         pip install numpy scipy pillow matplotlib openpyxl python-pptx
  4. Run it on your deck:
         python blot_pipeline.py deck yourdeck.pptx
     Everything lands in a new folder "deck_out": Quant_PrismReady.xlsx (fold changes,
     replicates, stats) and a check_<panel>.png overlay for every panel. Open each overlay
     to confirm the lanes sit on the bands before you trust that panel.

Commands
  -) single   blot.png --lanes "M,D1,D2" --control-image actin.png --out results
                                           quantify ONE blot strip (one antibody, lanes across), on its own or
                                           against a separate loading-control strip with the same lanes. The two
                                           strips are stacked and run through the same machinery as 'run'.
  0) auto     deck.pptx  --out results     one step: rebuild a clean blot deck as one aligned image, read the
                                           row names and lane names off the slide, write the config and run.
                                           Row pictures stacked with lanes aligned; a text box left of each row
                                           names it (control named GAPDH/ACTIN/TUBULIN... or --control NAME);
                                           a text box above the rows holds the lane names (or --lanes a,b,c).
  *) deck     deck.pptx  --out results     read a WHOLE deck exactly as prepared. On each slide every block of
                                           stacked blot strips under one shared lane header is one experiment (two
                                           blocks side by side are read as two). Each strip is named by the text box
                                           beside it; only the protein name goes on the graph, while the S-number
                                           (membrane id) and the exposure tag (SE/ME/LE/HE) are kept for reference.
                                           Lane names are read from the header, including a two-row header (group
                                           names above, timepoints below -> D1-24, D1-48, D1-60 ...). Each protein is
                                           quantified against the loading control on its block; replicates are the
                                           separate membranes (S-numbers) of a protein, or, when there is only one
                                           membrane, that membrane's different exposures. One workbook for the deck.
  1) extract  deck.pptx  outdir            pull every picture out of a PowerPoint (slide crop is applied),
                                           and write index.csv with slide number, slide heading and image size
  2) init     image.png  --lanes 13 --out cfg.json
                                           draft a config for one blot image by auto-detecting strips and lanes
                                           (always check check_<panel>.png and edit the JSON)
  3) run      cfg.json   --out results     quantify every panel in the config and write
                                             Quant_PrismReady.xlsx   (Raw, Summary, Run_log, Report, one Prism sheet per metric)
                                             panel_<name>.png        (blot crop + bar plots, side by side)
                                             heatmap_<name>.png      (log2 fold-change heatmap, lanes x metrics, flagged cells marked)
                                             check_<name>.png        (overlay to confirm strips and lanes)
                                             figures_index.csv       (one numbered legend per figure, panels and heatmaps)
                                             Results.md              (auto-written results paragraph per panel, plus a methods paragraph)
  4) selftest --out dir                    generate a synthetic blot of known composition, quantify it, and check the
                                           recovered fold changes and the quality-control flags against the planted truth

Method
  * image is inverted so bands are positive; for each strip the background is a low percentile of the strip
  * each lane is integrated in a window centred on the lane (lane centres refined on the loading-control strip)
  * three measurements per band, made with three background percentiles / window widths / 1 px shifts
    (technical repeats; they describe measurement stability, not biological variation)
  * metric = target / loading control (or target / total protein), then divided by the reference lane(s)
  * mode "mocksub": mock-lane signal is subtracted (for proteins absent in mock) and values are shown relative to the highest lane
  * quality control, per band: a band is flagged "saturated" when part of its window is at the black point of the film
    (its intensity is then an underestimate), and "undetectable" when its peak does not rise above the local background.
    A lane whose loading control is undetectable cannot give a trustworthy ratio and is left out of that metric, never
    counted as zero (the same rule as a known()/skip filter: not measured is not the same as zero)
  * multiple testing: p values vs the reference lane are corrected by Benjamini-Hochberg over the tests actually run in that
    metric only (family = number of real tests, no padding)
  * biological replicates: give panels the same "group" name and the same lane labels; the Prism sheet then has
    one row per biological replicate (mean of its 3 measurements) and Summary reports n, mean, SD, SEM and a
    Welch t-test against the reference lane when n >= 3
  * every run ends with a house-rules check; nothing here is a matter of taste, each rule was learned by getting it wrong

Requires: numpy scipy pillow matplotlib openpyxl python-pptx
"""
import argparse, json, os, csv, re, sys, tempfile
try:
    import numpy as np
    from PIL import Image, ImageDraw
    from scipy.ndimage import uniform_filter1d, uniform_filter
    from scipy.signal import find_peaks
    from scipy import stats
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from openpyxl import Workbook
    from openpyxl.styles import Font
except ImportError as _e:
    sys.exit("This pipeline needs a library that is not installed (%s).\n"
             "Install all of them once, then run again:\n"
             "    pip install numpy scipy pillow matplotlib openpyxl python-pptx\n" % _e.name)

P_FLOOR = 1e-16
def bh(p):
    """Benjamini-Hochberg q values. Pass ONLY the p values of tests that were actually run (no padding with untested rows)."""
    p = np.asarray(p, float); m = len(p); o = np.argsort(p); q = np.empty(m); run = 1.0
    for i in range(m-1, -1, -1):
        run = min(run, p[o[i]]*m/(i+1)); q[o[i]] = run
    return q

def sig3(a):
    """Three significant figures so a very small p keeps its size; a p that underflows to 0 is reported as the floor 1e-16."""
    a = float(a)
    if a == 0: a = P_FLOOR
    return float(f"{a:.2e}") if a < 1e-3 else round(a, 4)

SETTINGS = [(25, 0.38, 0), (15, 0.30, -1), (35, 0.46, 1)]   # (background percentile, window half-width x spacing, x shift px)
PALETTE = {"G1": "#b2182b", "G2": "#ef8a62", "G3": "#2166ac", "G4": "#67a9cf"}  # optional per-group bar colours (lane labels starting G1..G4)

# ---- quality-control thresholds, in grey levels on the inverted (0..255) image ----
SAT_LEVEL = 250.0     # inverted intensity at or above this is at the black point: the film has saturated
SAT_FRAC = 0.015      # a band is saturated if at least this fraction of its window is at the black point
DETECT_MARGIN = 6.0   # a band is detectable if its peak rises this many grey levels above the local background

def _need_pptx():
    try:
        from pptx import Presentation
        return Presentation
    except ImportError:
        sys.exit("Reading a PowerPoint needs the python-pptx library. Install it once:\n"
                 "    pip install python-pptx\n")

# ------------------------------------------------------------------ extract
def cmd_extract(a):
    Presentation = _need_pptx()
    from pptx.enum.shapes import MSO_SHAPE_TYPE
    import io
    prs = Presentation(a.pptx); os.makedirs(a.outdir, exist_ok=True)
    rows = []
    def pics(shapes):
        for s in shapes:
            if s.shape_type == MSO_SHAPE_TYPE.GROUP: yield from pics(s.shapes)
            elif s.shape_type == MSO_SHAPE_TYPE.PICTURE: yield s
    for i, slide in enumerate(prs.slides, 1):
        texts = [sh.text_frame.text.strip().replace("\n", " ") for sh in slide.shapes if sh.has_text_frame and sh.text_frame.text.strip()]
        head = texts[0] if texts else ""
        for j, p in enumerate(pics(slide.shapes), 1):
            try:
                im = Image.open(io.BytesIO(p.image.blob)).convert("RGB")
                w, h = im.size
                l, r, t, b = p.crop_left, p.crop_right, p.crop_top, p.crop_bottom      # apply the crop shown on the slide
                if any([l, r, t, b]): im = im.crop((int(w*l), int(h*t), int(w*(1-r)), int(h*(1-b))))
                fn = f"slide{i:02d}_pic{j}.png"; im.save(os.path.join(a.outdir, fn))
                rows.append([i, fn, im.size[0], im.size[1], head, " | ".join(texts[1:6])])
            except Exception as e:
                print("skip", i, j, e)
    with open(os.path.join(a.outdir, "index.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["slide", "file", "width", "height", "slide_heading", "other_text"]); w.writerows(rows)
    print(f"{len(rows)} pictures written to {a.outdir}; see index.csv")

# ------------------------------------------------------------------ helpers
def load_inv(path):
    return 255.0 - np.array(Image.open(path).convert("L"), float)

def lattice(first, last, n):
    return [round(first + (last - first) * i / (n - 1), 1) for i in range(n)]

def refine(profile, xs, sp):
    s = uniform_filter1d(profile, 5); out = []
    for x in xs:
        lo, hi = int(max(0, x - 0.33*sp)), int(min(len(s) - 1, x + 0.33*sp))
        out.append(lo + int(np.argmax(s[lo:hi+1])))
    return out

def get_lanes(p):
    if "lanes" in p:
        return [l[0] for l in p["lanes"]], [float(l[1]) for l in p["lanes"]]
    labels = p["lane_labels"]; return labels, lattice(p["lane_first"], p["lane_last"], len(labels))

def measure(A, box, xs, bgp, hwf, sp, shift):
    x0, x1, y0, y1 = box; S = A[y0:y1, :]
    bg = np.percentile(S[:, x0:x1], bgp); hw = max(2, int(round(hwf*sp)))
    return [float(np.clip(S[:, int(x+shift)-hw:int(x+shift)+hw+1] - bg, 0, None).sum()) for x in xs]

def qc_lane(A, box, xs, sp, shift=0):
    """Per-lane quality control on one strip, computed once on the raw inverted image:
    the fraction of the band window at the film's black point (saturation) and whether
    the band peak rises above the local background (detectability)."""
    x0, x1, y0, y1 = box; S = A[y0:y1, :]
    bg = float(np.percentile(S[:, x0:x1], 25)); hw = max(2, int(round(0.38*sp)))
    out = []
    for x in xs:
        w = S[:, int(x+shift)-hw:int(x+shift)+hw+1]
        sat = float((w >= SAT_LEVEL).mean()) if w.size else 0.0
        # smooth before taking the peak, so a single noise pixel cannot make a faint band look detectable
        peak = float(uniform_filter(w, size=3).max() - bg) if w.size else 0.0
        out.append({"sat_fraction": round(sat, 4), "peak_over_bg": round(peak, 1),
                    "saturated": sat >= SAT_FRAC, "detectable": peak >= DETECT_MARGIN})
    return out

def quantify(p, base):
    A = load_inv(os.path.join(base, p["image"])); labels, xs = get_lanes(p)
    sp = float(np.median(np.diff(xs))) if len(xs) > 2 else 60.0
    xr = list(xs)
    ctrl = p.get("control")
    if ctrl and p.get("refine", True):
        x0, x1, y0, y1 = p["strips"][ctrl]; prof = A[y0:y1, x0:x1].sum(0)
        xr = [x0 + v for v in refine(prof, [x - x0 for x in xs], sp)]
    raw = {n: np.array([measure(A, b, xr, bg, hw, sp, sh) for bg, hw, sh in SETTINGS]) for n, b in p["strips"].items()}
    qc = {n: qc_lane(A, b, xr, sp) for n, b in p["strips"].items()}
    return labels, xr, sp, raw, qc

def compute_metric(m, labels, raw):
    num = raw[m["num"]]; den = raw[m["den"]] if m.get("den") else None
    v = num / np.maximum(den, 1e-9) if den is not None else num.copy()
    sel = [labels.index(l) for l in m["lanes"]] if m.get("lanes") else list(range(len(labels)))
    if m.get("mode", "fold") == "mocksub":
        mock = [labels.index(l) for l in m["mock"]]
        v = np.clip(v - v[:, mock].mean(1, keepdims=True), 0, None)
        v = v / np.maximum(v.max(1, keepdims=True), 1e-12)
    else:
        ref = [labels.index(l) for l in m["ref"]]
        v = v / v[:, ref].mean(1, keepdims=True)
    return [labels[i] for i in sel], v[:, sel]

def metric_flags(m, labels, qc):
    """For one metric, the quality-control flags per lane, and the lanes to drop
    (undetectable loading control) so they are never reported as a real ratio."""
    numqc = qc[m["num"]]; den = m.get("den"); denqc = qc[den] if den else None
    flags = {}; drop = set()
    for i, l in enumerate(labels):
        f = []
        if numqc[i]["saturated"]: f.append("target saturated: intensity underestimated")
        if not numqc[i]["detectable"]: f.append("target undetectable")
        if denqc is not None and not denqc[i]["detectable"]:
            f.append("loading control undetectable: ratio dropped"); drop.add(l)
        if f: flags[l] = f
    return flags, drop

def color_for(label, ref):
    if label in ref: return "#9e9e9e"
    for k, c in PALETTE.items():
        if label.startswith(k): return c
    return "#4d4d4d" if label.lower().startswith(("m", "ctrl", "sh")) else "#2166ac"

def legend_for(name, p, res):
    """A numbered legend for a panel figure: what it is, what was measured, which
    lane is the reference, and any band the quality control flagged."""
    metrics = "; ".join(m["name"] for m, _, _, _ in res)
    nflag = sum(len(fl) for _, _, _, fl in res)
    bits = [f"Panel {name}. {p.get('title', name)}.",
            f"The blot crop is shown at left and the quantified metrics at right ({metrics}).",
            "Each bar is the mean of three technical measurements of the same band, made with different",
            "background and window settings; the dots are those three measurements and the whisker is their",
            "standard deviation. Signal is target over loading control, divided by the reference lane."]
    if nflag:
        bits.append(f"{nflag} band(s) carried a quality-control flag (saturation or an undetectable band); "
                    "these are named in the Run_log sheet and should be read with care.")
    else:
        bits.append("No band carried a quality-control flag.")
    return " ".join(bits)

# ------------------------------------------------------------------ written report (borrowed from the DOM/flagship pipelines: analyse, then write it up)
def methods_text():
    """A methods paragraph in plain declarative voice, true of every run."""
    return ("Band intensities were quantified from the blot images with the blot pipeline. Each image was "
            "inverted so that a darker band gave a higher value, a local background was subtracted as a low "
            "percentile of each strip, and each lane was integrated in a fixed window centred on the lane, with "
            "lane centres refined on the loading-control strip. Every band was measured three times, with three "
            "background and window settings, and checked for saturation and for detectability. The target signal "
            "was divided by the loading control and expressed relative to the reference lane. A lane whose loading "
            "control was undetectable was excluded from that metric rather than counted as zero. Where independent "
            "experiments were grouped, lanes were tested against the reference with a Welch t-test and corrected "
            "across the tests actually run by the Benjamini-Hochberg procedure.")

def write_results_text(name, p, res):
    """Turn one panel's numbers into a results paragraph, the way the other pipelines do."""
    out = []
    for m, ln, v, selfl in res:
        mean = v.mean(0); ref = ", ".join(m.get("ref", m.get("mock", [])) or ["the reference"])
        lo = int(np.argmin(mean)); hi = int(np.argmax(mean)); mode = m.get("mode", "fold")
        s = [f"{m['name']}. Signal was quantified in {len(ln)} lanes as {m['num']}" +
             (f" over {m['den']}" if m.get("den") else "") +
             (f", each lane relative to {ref}." if mode == "fold"
              else ", with the mock signal subtracted and values scaled to the highest lane.")]
        if mode == "fold":
            s.append(f"The lowest signal was in lane {ln[lo]}, at {mean[lo]*100:.0f} percent of {ref}, and the "
                     f"highest in lane {ln[hi]}, at {mean[hi]:.2f}-fold.")
        nflag = len(selfl)
        if nflag:
            reasons = sorted({f.split(":")[0] for fs in selfl.values() for f in fs})
            s.append(f"{nflag} of {len(ln)} bands were flagged by quality control ({'; '.join(reasons)}); those "
                     f"values are underestimates and were read with care.")
        else:
            s.append("No band was flagged by quality control.")
        out.append(" ".join(s))
    tech = ("These are three technical measurements of one blot and describe how stable the densitometry is; for "
            "biological significance, load independent experiments as grouped panels and read the Welch test and "
            "the Benjamini-Hochberg q in the Summary sheet.")
    return f"{p.get('title', name)}.\n\n" + "\n\n".join(out) + "\n\n" + tech

def make_heatmap(name, p, res, outpath):
    """A fold-change heatmap for one panel: lanes down, metrics across, log2 fold vs the
    reference lane, with a flagged band marked. Mirrors the summary heatmaps editors expect."""
    if not res: return None
    metrics = [m["name"].split(",")[0] for m, _, _, _ in res]; lanes = res[0][1]
    M = np.full((len(lanes), len(res)), np.nan); flagged = np.zeros_like(M, bool)
    for j, (m, ln, v, selfl) in enumerate(res):
        mean = v.mean(0); idx = {l: i for i, l in enumerate(ln)}
        for i, l in enumerate(lanes):
            if l in idx:
                M[i, j] = np.log2(max(mean[idx[l]], 1e-6)); flagged[i, j] = l in selfl
    vmax = float(np.nanmax(np.abs(M))) or 1.0
    fig, ax = plt.subplots(figsize=(max(2.4, 0.7*len(res)+1.6), max(2.6, 0.27*len(lanes)+1.1)), dpi=170)
    im = ax.imshow(M, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(metrics))); ax.set_xticklabels(metrics, rotation=30, ha="right", fontsize=7)
    ax.set_yticks(range(len(lanes))); ax.set_yticklabels(lanes, fontsize=6.5)
    for i in range(len(lanes)):
        for j in range(len(res)):
            if np.isfinite(M[i, j]):
                ax.text(j, i, "x" if flagged[i, j] else f"{2**M[i, j]:.1f}", ha="center", va="center",
                        fontsize=5.5, color="k")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04); cb.set_label("log2 fold vs reference", fontsize=7)
    cb.ax.tick_params(labelsize=6)
    ax.set_title(f"{name}: fold-change heatmap", fontsize=8)
    fig.tight_layout(); fig.savefig(outpath, bbox_inches="tight"); plt.close(fig); return outpath

# ------------------------------------------------------------------ house rules
def check_results(results):
    """Every rule here was learned by getting a blot quantification wrong. Each names
    what is wrong and what to do about it."""
    bad = []
    for name, (labels, xr, sp, raw, qc, res) in results.items():
        for m, ln, v, fl in res:
            if v.size == 0 or len(ln) < 2:
                bad.append(f"{name}/{m['name']}: fewer than two lanes survived; nothing to compare")
            if not np.isfinite(v).all():
                bad.append(f"{name}/{m['name']}: a value is not finite, so a band or a control is missing")
            ref = m.get("ref", m.get("mock", []))
            # reference lane must itself have a detectable loading control
            for r in ref:
                if r in labels:
                    i = labels.index(r)
                    if m.get("den") and not qc[m["den"]][i]["detectable"]:
                        bad.append(f"{name}/{m['name']}: the reference lane {r} has an undetectable loading "
                                   f"control, so every fold value in this metric rests on a bad denominator")
            for l, fs in fl.items():
                for f in fs:
                    if "saturated" in f:
                        bad.append(f"{name}/{m['name']}: lane {l} target band is saturated; its fold is an "
                                   f"underestimate. Use a shorter exposure of the same blot")
    return bad

# ------------------------------------------------- editable PowerPoint figures
def _add_custom_error_bars(chart, errs):
    """Add per-point (custom) error bars = SEM to the first series, via raw chart XML."""
    from pptx.oxml import parse_xml
    from pptx.oxml.ns import nsdecls, qn
    ser = chart.plots[0].series[0]._element
    pts = "".join('<c:pt idx="%d"><c:v>%r</c:v></c:pt>' % (i, float(e)) for i, e in enumerate(errs))
    n = len(errs)
    xml = ('<c:errBars %s><c:errDir val="y"/><c:errBarType val="both"/><c:errValType val="cust"/>'
           '<c:noEndCap val="0"/>'
           '<c:plus><c:numLit><c:formatCode>General</c:formatCode><c:ptCount val="%d"/>%s</c:numLit></c:plus>'
           '<c:minus><c:numLit><c:formatCode>General</c:formatCode><c:ptCount val="%d"/>%s</c:numLit></c:minus>'
           '</c:errBars>') % (nsdecls('c'), n, pts, n, pts)
    el = parse_xml(xml)
    cat = ser.find(qn('c:cat'))
    (cat.addprevious(el) if cat is not None else ser.append(el))

def _build_editable_pptx(out, specs):
    """One slide per metric: an editable title, the blot image, and a NATIVE PowerPoint
    bar chart (title, axis titles, legend, data and SEM error bars all editable in PPT)."""
    try:
        from pptx import Presentation
        from pptx.util import Inches, Pt
        from pptx.chart.data import CategoryChartData
        from pptx.enum.chart import XL_CHART_TYPE, XL_LEGEND_POSITION
    except Exception:
        return None
    prs = Presentation(); prs.slide_width = Inches(13.33); prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]
    for sp in specs:
        for met in sp["metrics"]:
            slide = prs.slides.add_slide(blank)
            tb = slide.shapes.add_textbox(Inches(0.4), Inches(0.2), Inches(12.5), Inches(0.6))
            tb.text_frame.text = sp["title"]
            tb.text_frame.paragraphs[0].font.size = Pt(20); tb.text_frame.paragraphs[0].font.bold = True
            if sp.get("crop") and os.path.exists(sp["crop"]):
                try: slide.shapes.add_picture(sp["crop"], Inches(0.4), Inches(1.0), height=Inches(1.5))
                except Exception: pass
            cd = CategoryChartData(); cd.categories = met["cats"]; cd.add_series("fold", met["vals"])
            gf = slide.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, Inches(0.4), Inches(2.8), Inches(12.5), Inches(4.4), cd)
            ch = gf.chart
            ch.has_title = True; ch.chart_title.text_frame.text = met["name"]
            ch.has_legend = True; ch.legend.position = XL_LEGEND_POSITION.BOTTOM; ch.legend.include_in_layout = False
            try:
                ch.value_axis.has_title = True; ch.value_axis.axis_title.text_frame.text = met.get("ytitle", "fold / control")
                ch.category_axis.has_title = True; ch.category_axis.axis_title.text_frame.text = "Lane"
            except Exception: pass
            if met.get("err"):
                try: _add_custom_error_bars(ch, met["err"])
                except Exception: pass
    p = os.path.join(out, "Editable_Figures.pptx"); prs.save(p); return p

# ------------------------------------------------------------------ run
def cmd_run(a):
    cfg = json.load(open(a.config)); base = os.path.dirname(os.path.abspath(a.config)); os.makedirs(a.out, exist_ok=True)
    wb = Workbook(); ws0 = wb.active; ws0.title = "README"
    for line in ["Blot quantification, Prism-ready", "",
                 "Raw_Intensities: integrated band intensity, three measurements per band (technical repeats), with QC per band.",
                 "Summary: mean, SD, SEM and CV of the three technical repeats per lane; for panels sharing a 'group', mean/SD/SEM across biological replicates; QC note per lane.",
                 "Run_log: every panel and metric, whether it ran, and every lane dropped or flagged with the reason.",
                 "Prism_* sheets: Column table layout. One column per lane, rows are the three technical repeats (single blot) or the biological replicates (grouped panels).",
                 "Technical repeats measure how stable the densitometry is. They are NOT biological replicates; do not run ANOVA on them.",
                 "mocksub metrics: mock signal subtracted, values relative to the highest lane.",
                 "A lane whose loading control is undetectable is dropped from that metric, never reported as zero."]:
        ws0.append([line])
    wr = wb.create_sheet("Raw_Intensities"); wr.append(["Panel", "Strip", "Lane", "Measure1", "Measure2", "Measure3", "Saturated", "Detectable", "Peak over background"])
    wsu = wb.create_sheet("Summary"); wsu.append(["Panel", "Group", "Metric", "Lane", "n", "Mean", "SD", "SEM", "CV%", "Welch p vs reference (n>=3)", "BH q (family = tests run in this metric)", "QC"])
    wlog = wb.create_sheet("Run_log"); wlog.append(["Panel", "Metric", "Status", "Detail"])
    wrep = wb.create_sheet("Report"); wrep.append(["Panel", "Title", "Auto-written results"])
    groups = {}; results = {}; flagmap = {}
    for name, p in cfg["panels"].items():
        try:
            labels, xr, sp, raw, qc = quantify(p, base)
        except Exception as e:
            wlog.append([name, "(all)", "failed", str(e)[:120]]); print("panel failed:", name, e); continue
        for s, arr in raw.items():
            for i, l in enumerate(labels):
                q = qc[s][i]
                wr.append([name, s, l] + [round(float(x), 1) for x in arr[:, i]] +
                          ["yes" if q["saturated"] else "", "yes" if q["detectable"] else "no", q["peak_over_bg"]])
        res = []
        for mi, m in enumerate(p["metrics"]):
            try:
                fl, drop = metric_flags(m, labels, qc)
                drop |= set(p.get("skip_lanes", []))
                if not m.get("lanes"):
                    m["lanes"] = [l for l in labels if l not in drop]
                ln, v = compute_metric(m, labels, raw)
                selflags = {l: fl[l] for l in ln if l in fl}
                res.append((m, ln, v, selflags))
                groups.setdefault((p.get("group", name), m["name"]), []).append((name, m, ln, v))
                detail = "; ".join(f"{l}: {', '.join(fs)}" for l, fs in fl.items()) or "clean"
                wlog.append([name, m["name"], "run", f"{len(ln)} lanes used; " + detail])
            except Exception as e:
                wlog.append([name, m.get("name", f"metric{mi}"), "failed", str(e)[:120]])
        results[name] = (labels, xr, sp, raw, qc, res)
        # overlay
        im = Image.open(os.path.join(base, p["image"])).convert("RGB"); d = ImageDraw.Draw(im)
        for s, (x0, x1, y0, y1) in p["strips"].items():
            d.rectangle((x0, y0, x1, y1), outline=(255, 0, 0)); d.text((x0 + 2, y0 + 1), s, fill=(255, 0, 0))
            for x in xr: d.line((x - .38*sp, y0, x - .38*sp, y1), fill=(0, 170, 0)); d.line((x + .38*sp, y0, x + .38*sp, y1), fill=(0, 170, 0))
        xs0 = min(b[0] for b in p["strips"].values()); xs1 = max(b[1] for b in p["strips"].values())
        ys0 = min(b[2] for b in p["strips"].values()); ys1 = max(b[3] for b in p["strips"].values())
        im.crop((max(0, xs0-60), max(0, ys0-30), min(im.width, xs1+20), min(im.height, ys1+20))).save(os.path.join(a.out, f"check_{name}.png"))
    # Prism sheets + summary
    used = set()
    for (g, mname), lst in groups.items():
        ln = lst[0][2]
        if len(lst) == 1:
            rows = lst[0][3]; kind = "technical"
        else:
            if any(x[2] != ln for x in lst): print("WARNING: lane labels differ inside group", g)
            rows = np.array([x[3].mean(0) for x in lst]); kind = "biological"
        sh = re.sub(r"[\[\]\*\?/\\:]", "", f"Prism_{g}_{mname}")[:31]
        k = 1
        while sh in used: sh = sh[:28] + f"_{k}"; k += 1
        used.add(sh); w = wb.create_sheet(sh); w.append(ln)
        for r in rows: w.append([round(float(x), 4) for x in r])
        ref = lst[0][1].get("ref", lst[0][1].get("mock", [ln[0]])); ri = ln.index(ref[0]) if ref[0] in ln else 0
        pvals = {}
        if kind == "biological" and rows.shape[0] >= 3:
            for i in range(len(ln)):
                if i != ri: pvals[i] = float(stats.ttest_ind(rows[:, i], rows[:, ri], equal_var=False).pvalue)
        qv = dict(zip(pvals.keys(), bh(list(pvals.values())))) if pvals else {}
        # merge QC flags across the panels in this group, by lane
        lane_flag = {}
        for name2, (labels2, xr2, sp2, raw2, qc2, res2) in results.items():
            for mm, lln, vv, selfl in res2:
                if mm["name"] == mname and name2 in [x[0] for x in lst]:
                    for l, fs in selfl.items(): lane_flag.setdefault(l, set()).update(fs)
        for i, l in enumerate(ln):
            col = rows[:, i]; n = len(col); sd = col.std(ddof=1) if n > 1 else float("nan")
            wsu.append([lst[0][0] if kind == "technical" else "(group)", g, mname, l, f"{n} {kind}", round(float(col.mean()), 4), round(float(sd), 4), round(float(sd/np.sqrt(n)), 4), round(float(sd/max(col.mean(), 1e-9)*100), 1),
                        sig3(pvals[i]) if i in pvals else "", sig3(qv[i]) if i in qv else "", "; ".join(sorted(lane_flag.get(l, []))) ])
    for w in (ws0, wr, wsu, wlog, wrep):
        for c in w[1]: c.font = Font(bold=True)
    # plots + figure index + heatmaps + written report
    figrows = []; report_blocks = []; specs = []
    for name, p in cfg["panels"].items():
        if name not in results: continue
        labels, xr, sp, raw, qc, res = results[name]
        im = Image.open(os.path.join(base, p["image"])).convert("RGB")
        xs0 = max(0, min(b[0] for b in p["strips"].values()) - 5); xs1 = min(im.width, max(b[1] for b in p["strips"].values()) + 5)
        ys0 = max(0, min(b[2] for b in p["strips"].values()) - 5); ys1 = min(im.height, max(b[3] for b in p["strips"].values()) + 5)
        crop = im.crop((xs0, ys0, xs1, ys1)); nm = max(1, len(res)); metrics_spec = []
        fig = plt.figure(figsize=(11, max(3.2, 1.9*nm)), dpi=170); gs = fig.add_gridspec(nm, 2, width_ratios=[1, 1.15], wspace=0.12, hspace=0.9)
        axb = fig.add_subplot(gs[:, 0]); axb.imshow(crop); axb.axis("off"); axb.set_title(p.get("title", name), fontsize=10)
        for k, (m, ln, v, selfl) in enumerate(res):
            ax = fig.add_subplot(gs[k, 1]); mean = v.mean(0); sd = v.std(0, ddof=1)
            ref = m.get("ref", m.get("mock", []))
            _n = max(1, v.shape[0]); _sem = (sd / (_n ** 0.5)) if _n > 1 else sd
            metrics_spec.append({"name": m["name"], "cats": [str(l) for l in ln],
                                 "vals": [float(x) for x in mean], "err": [float(x) for x in _sem],
                                 "ytitle": "fold / control" if m.get("mode", "fold") == "fold" else "signal"})
            ax.bar(range(len(ln)), mean, yerr=sd, color=[color_for(l, ref) for l in ln], capsize=2, width=0.75, error_kw=dict(lw=0.8))
            for r in range(v.shape[0]): ax.plot(range(len(ln)), v[r], ".", color="k", ms=2, alpha=0.5)
            for xi, l in enumerate(ln):
                if l in selfl: ax.text(xi, mean[xi], "*", ha="center", va="bottom", color="#b2182b", fontsize=11)
            ax.set_xticks(range(len(ln))); ax.set_xticklabels(ln, rotation=60, ha="right", fontsize=6.5); ax.set_title(m["name"], fontsize=8, loc="left")
            ax.spines[["top", "right"]].set_visible(False); ax.tick_params(axis="y", labelsize=7)
            if m.get("mode", "fold") == "fold": ax.axhline(1, color="#888", lw=0.6, ls=":")
        fig.savefig(os.path.join(a.out, f"panel_{name}.png"), bbox_inches="tight"); plt.close(fig)
        _cp = os.path.join(a.out, f"blotcrop_{name}.png")
        try: crop.save(_cp)
        except Exception: _cp = None
        specs.append({"title": p.get("title", name), "crop": _cp, "metrics": metrics_spec})
        figrows.append([len(figrows)+1, f"panel_{name}.png", name, p.get("title", name), legend_for(name, p, res)])
        # fold-change heatmap (manuscript/deck ready), its own numbered legend
        hp = os.path.join(a.out, f"heatmap_{name}.png"); make_heatmap(name, p, res, hp)
        if os.path.exists(hp):
            figrows.append([len(figrows)+1, f"heatmap_{name}.png", name, p.get("title", name) + " (fold-change heatmap)",
                            f"Figure. Fold-change heatmap for {name}. Each cell is the log2 fold change of a lane "
                            f"versus the reference lane for the metric named in its column; blue is higher than the "
                            f"reference and red is lower. A cell marked x is a band that quality control flagged "
                            f"(saturated or undetectable) and should be read as an underestimate."])
        # auto-written results, into the workbook Report sheet and the Results file
        block = write_results_text(name, p, res); report_blocks.append(block)
        wrep.append([name, p.get("title", name), block])
    try:
        _pp = _build_editable_pptx(a.out, specs)
        if _pp: print("Editable figures (PowerPoint, native charts): %s" % _pp)
    except Exception as _pe:
        print("note: editable PowerPoint not written (%s)" % _pe)
    with open(os.path.join(a.out, "figures_index.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["S. No.", "File", "Panel", "Title", "Legend"]); w.writerows(figrows)
    with open(os.path.join(a.out, "Results.md"), "w", encoding="utf-8") as f:
        f.write("# Results (auto-written)\n\n" + "\n\n".join(report_blocks) +
                "\n\n## Methods\n\n" + methods_text() + "\n")
    for c in wrep[1]: c.font = Font(bold=True)
    wb.save(os.path.join(a.out, "Quant_PrismReady.xlsx"))
    # house rules
    problems = check_results(results)
    print("done:", os.path.join(a.out, "Quant_PrismReady.xlsx"))
    if problems:
        print(f"{len(problems)} house-rule note(s):")
        for pr in problems: print("   " + pr)
    else:
        print("every house rule passed")
    return problems

# ------------------------------------------------------------------ init (draft config)
def cmd_init(a):
    A = load_inv(a.image); H, W = A.shape
    x_lo, x_hi = int(W*0.15), int(W*0.97)
    prof = np.percentile(A[:, x_lo:x_hi], 90, axis=1) - np.median(A[:, x_lo:x_hi], axis=1)
    prof = uniform_filter1d(prof, 5); thr = max(8.0, 0.25*prof.max())
    on = prof > thr; strips = []; i = 0
    while i < H:
        if on[i]:
            j = i
            while j < H and on[j]: j += 1
            if j - i >= 8: strips.append((i, j))
            i = j
        else: i += 1
    print(f"detected {len(strips)} strips (rows): {strips}")
    if not strips: sys.exit("no strips found; set boxes by hand")
    ci = max(range(len(strips)), key=lambda k: A[strips[k][0]:strips[k][1], x_lo:x_hi].sum())   # strongest strip = loading control guess
    y0, y1 = strips[ci]; cp = uniform_filter1d(A[y0:y1, :].sum(0), 7)
    pk, _ = find_peaks(cp, distance=max(5, int(W*0.02)), prominence=0.08*cp.max())
    if a.lanes and len(pk) != a.lanes and len(pk) > 1:
        pk = np.array(lattice(pk[0], pk[-1], a.lanes)); print("peak count differs from --lanes; using an even lattice between first and last peak")
    labels = [f"L{i+1}" for i in range(len(pk))]
    xa, xb = int(pk[0] - 0.7*np.median(np.diff(pk))), int(pk[-1] + 0.7*np.median(np.diff(pk)))
    st = {f"S{k+1}": [xa, xb, s0 + 2, s1 - 2] for k, (s0, s1) in enumerate(strips)}
    ctrl = f"S{ci+1}"; name = os.path.splitext(os.path.basename(a.image))[0]
    cfg = {"panels": {name: {"title": name, "image": os.path.relpath(a.image, os.path.dirname(os.path.abspath(a.out))), "group": name,
            "strips": st, "lane_labels": labels, "lane_first": float(pk[0]), "lane_last": float(pk[-1]), "control": ctrl, "refine": True,
            "metrics": [{"name": f"{s}/{ctrl}, fold over {labels[0]}", "num": s, "den": ctrl, "ref": [labels[0]]} for s in st if s != ctrl]}}}
    json.dump(cfg, open(a.out, "w"), indent=1)
    print("draft config written:", a.out, "\nNext: rename strips (S1..) and lanes (L1..), set ref lanes, rename metrics, then run.")

# ------------------------------------------------------------------ selftest (planted answers)
def make_synthetic(out):
    """Render a synthetic blot of known composition and write its config and truth.
    Bands' integrated intensity is set from a known amount, so the recovered fold
    changes can be scored against the planted values. Three hard cases are planted:
    a saturated band, an undetectable target, and an undetectable loading control."""
    os.makedirs(out, exist_ok=True)
    lanes = ["Mock", "T1p5", "T2x", "T3x", "T0p5", "Sat", "CtrlLow"]
    fold = {"Mock": 1.0, "T1p5": 1.5, "T2x": 2.0, "T3x": 3.0, "T0p5": 0.5, "Sat": 8.0, "CtrlLow": 1.0}
    ctrl_amt = {l: 1.0 for l in lanes}; ctrl_amt["CtrlLow"] = 0.01
    W, H = 520, 180; lane_x = np.linspace(70, W - 60, len(lanes)); sp = float(np.median(np.diff(lane_x)))
    ys = {"Target": (40, 90), "Control": (110, 160)}
    def band(canvas, xc, y0, y1, peak):
        sx = 0.12*sp; yc = (y0+y1)/2; sy = (y1-y0)*0.30; peak = min(peak, 255*1.6)
        yy, xx = np.mgrid[0:H, 0:W]
        canvas += peak*np.exp(-((xx-xc)**2/(2*sx**2) + (yy-yc)**2/(2*sy**2)))
    def render(seed):
        rng = np.random.default_rng(seed); sig = np.zeros((H, W)); jit = lambda: 1.0+rng.normal(0, 0.06)
        for li, lane in enumerate(lanes):
            c = ctrl_amt[lane]*115.0*jit()                 # loading control, equal except CtrlLow
            t = (600.0 if lane == "Sat" else fold[lane]*38.0)*jit()  # Sat clips hard; others stay in the linear range
            band(sig, lane_x[li], *ys["Target"], t); band(sig, lane_x[li], *ys["Control"], c)
        grey = 245.0 - sig + rng.normal(0, 1.6, sig.shape) - np.linspace(0, 6, W)[None, :]
        return np.clip(grey, 0, 255).astype(np.uint8)
    for i in range(1, 4): Image.fromarray(render(100+i), "L").save(f"{out}/R{i}.png")
    strips = {"Target": [int(lane_x[0]-0.6*sp), int(lane_x[-1]+0.6*sp), ys["Target"][0]-6, ys["Target"][1]+6],
              "Control": [int(lane_x[0]-0.6*sp), int(lane_x[-1]+0.6*sp), ys["Control"][0]-6, ys["Control"][1]+6]}
    panels = {f"R{i}": {"title": f"Synthetic replicate {i}", "image": f"R{i}.png", "group": "synth",
              "strips": {k: list(v) for k, v in strips.items()},
              "lanes": [[l, float(lane_x[j])] for j, l in enumerate(lanes)], "control": "Control", "refine": True,
              "metrics": [{"name": "Target / Control, fold over Mock", "num": "Target", "den": "Control", "ref": ["Mock"]}]} for i in range(1, 4)}
    json.dump({"panels": panels}, open(f"{out}/config_synth.json", "w"), indent=1)
    return fold

def cmd_selftest(a):
    out = a.out; fold = make_synthetic(out)
    cfg = json.load(open(f"{out}/config_synth.json")); base = out
    # quantify all three replicates; average the recovered fold to remove jitter
    acc = {}; qc1 = drop1 = labels1 = None
    for pn in ("R1", "R2", "R3"):
        p = cfg["panels"][pn]; labels, xr, sp, raw, qc = quantify(p, base)
        m = p["metrics"][0]; fl, drop = metric_flags(m, labels, qc)
        m2 = dict(m); m2["lanes"] = [l for l in labels if l not in drop]
        ln, v = compute_metric(m2, labels, raw)
        for l, val in zip(ln, v.mean(0)): acc.setdefault(l, []).append(val)
        if pn == "R1": qc1, drop1, labels1 = qc, drop, labels
    rec = {l: float(np.mean(vs)) for l, vs in acc.items()}
    print("planted vs recovered fold, mean of three replicates (Target/Control over Mock):")
    xs, yv = [], []
    for l in labels1:
        r = rec.get(l); t = fold[l]
        if l in ("Sat", "CtrlLow"):
            print(f"  {l:8s} planted {t:<4} recovered {('dropped' if r is None else round(r,2))}  [hard case, not scored]")
            continue
        xs.append(t); yv.append(r)
        print(f"  {l:8s} planted {t:<4} recovered {r:.2f}")
    # Integrated-intensity densitometry is known to be nonlinear near the background
    # floor (brighter bands read proportionally high), so the linear-range lanes are
    # scored on the criteria a standard-curve validation uses, not a per-point tolerance:
    # strictly monotonic recovery, a high correlation with the planted amounts, and a
    # log-log slope near one. The three hard cases are scored on their quality-control flag.
    xa, ya = np.array(xs), np.array(yv)
    order = np.argsort(xa)
    mono = bool(np.all(np.diff(ya[order]) > 0))
    r_pear = float(np.corrcoef(xa, ya)[0, 1])
    slope = float(np.polyfit(np.log(xa), np.log(ya), 1)[0])
    print(f"\nLinear range: monotonic {mono}   Pearson r {r_pear:.4f}   log-log slope {slope:.3f}")
    lin_ok = mono and r_pear >= 0.99 and 0.80 <= slope <= 1.25
    sat_ok = qc1["Target"][labels1.index("Sat")]["saturated"]
    ctl_ok = ("CtrlLow" in drop1)
    print(f"QC: Sat flagged saturated: {sat_ok}   CtrlLow control dropped as undetectable: {ctl_ok}")
    allok = lin_ok and sat_ok and ctl_ok
    print("\nSELFTEST", "PASSED" if allok else "FAILED")
    return 0 if allok else 1

# ------------------------------------------------------------------ auto (clean PowerPoint in, full analysis out)
CONTROL_NAMES = ("gapdh", "actin", "b-actin", "beta-actin", "b actin", "tubulin",
                 "a-tubulin", "vinculin", "hsp90", "lamin", "ponceau", "loading")
_TOKENS = (",", "\t", ";", "|", "/")
def _emu(v): return float(v) if v is not None else 0.0

def _grp_tf(group, parent_tf):
    """A function mapping this group's child coordinates to absolute slide
    coordinates, composed with the parent's transform. Groups place their children in
    their own coordinate frame (chOff/chExt), scaled into the frame they sit in
    (off/ext); without this, a grouped picture's position is read wrong."""
    from pptx.oxml.ns import qn
    xfrm = group._element.find(qn("p:grpSpPr") + "/" + qn("a:xfrm"))
    if xfrm is None: return parent_tf
    off, ext = xfrm.find(qn("a:off")), xfrm.find(qn("a:ext"))
    cho, che = xfrm.find(qn("a:chOff")), xfrm.find(qn("a:chExt"))
    if None in (off, ext, cho, che): return parent_tf
    ox, oy = int(off.get("x")), int(off.get("y")); ex, ey = int(ext.get("cx")), int(ext.get("cy"))
    cx, cy = int(cho.get("x")), int(cho.get("y")); kx, ky = int(che.get("cx")), int(che.get("cy"))
    sx, sy = (ex/kx if kx else 1.0), (ey/ky if ky else 1.0)
    def tf(l, t, w, h):
        return parent_tf(ox + (l-cx)*sx, oy + (t-cy)*sy, w*sx, h*sy)
    return tf

def _walk(shapes, tf):
    """Every picture and text box under these shapes, descending into groups, each
    with its absolute slide geometry (l, t, w, h)."""
    from pptx.enum.shapes import MSO_SHAPE_TYPE
    for s in shapes:
        if s.shape_type == MSO_SHAPE_TYPE.GROUP:
            yield from _walk(s.shapes, _grp_tf(s, tf))
        elif s.shape_type == MSO_SHAPE_TYPE.PICTURE:
            l, t, w, h = tf(_emu(s.left), _emu(s.top), _emu(s.width), _emu(s.height))
            yield ("pic", {"shape": s, "l": l, "t": t, "w": w, "h": h})
        elif s.has_text_frame and s.text_frame.text.strip():
            l, t, w, h = tf(_emu(s.left), _emu(s.top), _emu(s.width), _emu(s.height))
            yield ("txt", {"text": s.text_frame.text, "l": l, "t": t, "w": w, "h": h})

def _collect(slide):
    """Pictures and non-empty text boxes of a slide, groups included, with absolute
    geometry; each is a record with l, t, w, h."""
    ident = lambda l, t, w, h: (l, t, w, h)
    pics, texts = [], []
    for kind, rec in _walk(slide.shapes, ident):
        (pics if kind == "pic" else texts).append(rec)
    return pics, texts

def _crop_pic(pic):
    import io
    im = Image.open(io.BytesIO(pic.image.blob)).convert("RGB"); w, h = im.size
    l, r, t, b = pic.crop_left, pic.crop_right, pic.crop_top, pic.crop_bottom
    if any([l, r, t, b]): im = im.crop((int(w*l), int(h*t), int(w*(1-r)), int(h*(1-b))))
    return im

def _compose(recs):
    """Paste every row picture onto one white canvas at its slide position, so the
    lanes line up down the image. Returns the canvas and each row's pixel box."""
    imgs = [_crop_pic(r["shape"]) for r in recs]
    L = [r["l"] for r in recs]; T = [r["t"] for r in recs]
    Wd = [r["w"] for r in recs]; Ht = [r["h"] for r in recs]
    scale = float(np.median([im.width / w for im, w in zip(imgs, Wd) if w > 0]))
    minL, minT = min(L), min(T)
    CW = int(np.ceil((max(l+w for l, w in zip(L, Wd)) - minL) * scale))
    CH = int(np.ceil((max(t+h for t, h in zip(T, Ht)) - minT) * scale))
    canvas = Image.new("RGB", (CW, CH), (255, 255, 255)); boxes = []
    for im, l, t, w, h in zip(imgs, L, T, Wd, Ht):
        tw, th = max(1, round(w*scale)), max(1, round(h*scale))
        x0, y0 = round((l-minL)*scale), round((t-minT)*scale)
        canvas.paste(im.resize((tw, th)), (x0, y0)); boxes.append((x0, y0, x0+tw, y0+th))
    return canvas, boxes, (scale, minL, minT)

def _centre(r): return r["l"]+r["w"]/2.0, r["t"]+r["h"]/2.0

def _row_label(pic, texts, k):
    """Protein name for a strip, read from the nearest text box on EITHER side
    (left or right) at the strip's vertical level."""
    pt, pb, pl, pr, ph = pic["t"], pic["t"]+pic["h"], pic["l"], pic["l"]+pic["w"], pic["h"]
    best, gap = None, None
    for tb in texts:
        cx, cy = _centre(tb)
        if cy < pt-ph*0.2 or cy > pb+ph*0.2: continue
        if tb["l"]+tb["w"] <= pl:   g = pl - (tb["l"]+tb["w"])   # box to the left
        elif tb["l"] >= pr:         g = tb["l"] - pr             # box to the right
        else:                       continue                      # overlaps the strip
        if best is None or g < gap: best, gap = tb, g
    return best["text"].strip().splitlines()[0].strip() if best else f"Row{k+1}"

def _is_label_junk(text):
    """A side text box that is a molecular-weight marker, a bare number, a date or a
    kDa tag is not a protein name and must not be read as one."""
    t = " ".join(text.split())
    if not t: return True
    if re.fullmatch(r"\d{1,4}", t): return True
    if re.fullmatch(r"\d{1,2}[-/.]\d{1,2}[-/.]\d{2,4}", t): return True
    if re.fullmatch(r"(?i)\d*\s*k?da", t): return True
    if re.fullmatch(r"\d{1,3}\s*[-\u2013]\s*\d{1,3}", t): return True
    return False

def _is_date_kda(text):
    """A date or a kDa/marker box above the blot is not part of the lane header."""
    t = " ".join(text.split())
    if re.fullmatch(r"\d{1,2}[-/.]\d{1,2}[-/.]\d{2,4}", t): return True
    if re.search(r"(?i)\bk?da\b", t) and re.search(r"\d", t): return True
    if re.fullmatch(r"(?i)kda", t): return True
    return False

def _is_caption(text):
    """A title or caption above the blot (a long phrase, a connective word, or a month)
    is not a lane header. A box that is mostly lane tokens (M24, D1, 24, 48, Mock,
    Cytosol, ...) is a header, however long, and is always kept."""
    t = " ".join(text.split()); toks = t.split()
    lane_like = sum(1 for w in toks if re.fullmatch(
        r"(?i)(M\d*|D\d+|\d{1,3}|Mock|CCCP|Nig|Nt|EV|NS\d|CP|Cur|Baf|Cyto\w*|Nucle\w*|XAV|CHIR|iCRT\d*|sh\w+)", w))
    if toks and lane_like >= max(3, 0.6*len(toks)): return False
    if len(t) > 32: return True
    if re.search(r"(?i)\b(and|from|with|the|of|counterpart)\b", t): return True
    if re.search(r"(?i)(jan|feb|mar|apr|jun|jul|aug|sep|oct|nov|dec)[a-z]*", t): return True
    return False

def _control_lanes(gray_inv, box):
    """Lane centres from the loading-control strip, the lane count taken as the count
    that stays stable as the peak-prominence threshold is lowered, so one spurious or
    merged band cannot add or drop a lane."""
    from collections import Counter
    x0, y0, x1, y1 = box; W = max(1, x1 - x0)
    prof = uniform_filter1d(gray_inv[y0:y1, x0:x1].sum(0), 5)
    base = max(prof.max(), 1e-9); dist = max(4, int(W*0.035))
    cand = {}; counts = []
    for frac in (0.07, 0.06, 0.05, 0.04, 0.03, 0.025, 0.02, 0.015):
        pk, _ = find_peaks(prof, distance=dist, prominence=frac*base)
        counts.append(len(pk)); cand.setdefault(len(pk), [x0 + float(p) for p in pk])
    good = [c for c in counts if c >= 2]
    mode = Counter(good).most_common(1)[0][0] if good else (counts[-1] or 2)
    return cand.get(mode, cand[max(cand)] if cand else [])

def _nearest_text(pic, texts):
    """Full text of the label box nearest a strip, on either side at its level."""
    pt, pb, pl, pr, ph = pic["t"], pic["t"]+pic["h"], pic["l"], pic["l"]+pic["w"], pic["h"]
    best, gap = None, None
    for tb in texts:
        cx, cy = _centre(tb)
        if cy < pt-ph*0.2 or cy > pb+ph*0.2: continue
        if _is_label_junk(tb["text"]): continue
        if tb["l"]+tb["w"] <= pl:   g = pl - (tb["l"]+tb["w"])
        elif tb["l"] >= pr:         g = tb["l"] - pr
        else:                       continue
        if best is None or g < gap: best, gap = tb, g
    return best["text"] if best else ""

def _protein_name(label):
    """Protein name for a graph: the leading name with the S-number and the exposure
    tag removed, so the figure points at the protein, not the sample number."""
    t = " ".join(label.replace("\n", " ").split())
    t = re.split(r"(?i)\bS\d{2,3}\b", t)[0]
    t = re.split(r"(?i)\b[HLMS]\s*/\s*E\b", t)[0]
    t = re.sub(r"(?i)\b(HiExpo|Hi\s*Expo|OE|bad)\b", "", t)
    t = t.strip(" /,-|")
    return t or (label.split()[0] if label.split() else "unlabeled")

def _exposure(label):
    """Short exposure tag from a label (HE, ME, SE, LE, HiExpo, OE), else empty."""
    m = re.search(r"(?i)\b([HLMS])\s*/\s*E\b", label)
    if m: return m.group(1).upper()+"E"
    if re.search(r"(?i)(HiExpo|Hi\s*Expo)", label): return "HiExpo"
    m = re.search(r"(?i)\b(SE|ME|HE|LE|OE)\b", label)
    return m.group(1).upper() if m else ""

def _pick_control(items, override=None):
    """Loading-control strip for a slide. A saturated control (high exposure) is
    preferred, the usual way to show equal loading. items: list of (name, full_label)."""
    if override:
        m = next((n for n, f in items if override.lower() in n.lower() or override.lower() in f.lower()), None)
        if m: return m
    lc = [(n, f) for n, f in items if any(c in n.lower() for c in CONTROL_NAMES)]
    if not lc: return None
    sat = [n for n, f in lc if _exposure(f) in ("HE", "HIEXPO", "HiExpo", "OE")]
    return sat[0] if sat else lc[0][0]

def _lane_names(texts, top_pic_t):
    above = [tb for tb in texts if _centre(tb)[1] < top_pic_t]
    if not above: return []
    if len(above) == 1:
        s = above[0]["text"].strip()
        for t in _TOKENS: s = s.replace(t, " ")
        return [w for w in s.split() if w]
    above.sort(key=lambda tb: _centre(tb)[0])
    return [tb["text"].strip().splitlines()[0].strip() for tb in above]

def _header_rows(texts, top_pic_t):
    """Text boxes above the blot, grouped into stacked rows by vertical position
    (top to bottom), so a lane can be described by several rows (e.g. a time-point
    row and a condition row) instead of a single line."""
    above = [tb for tb in texts if _centre(tb)[1] < top_pic_t]
    if not above: return []
    hs = sorted(tb["h"] for tb in above); mh = hs[len(hs)//2] or 1.0
    above.sort(key=lambda tb: _centre(tb)[1])
    rows, cur, base = [], [above[0]], _centre(above[0])[1]
    for tb in above[1:]:
        cy = _centre(tb)[1]
        if cy - base <= mh*0.7: cur.append(tb)
        else: rows.append(cur); cur, base = [tb], cy
    rows.append(cur)
    return rows

def _row_anchors(row, minL, scale):
    """Each label in a header row placed at its pixel x. A box holding several
    tokens (e.g. 'M JC1 M JC1 ...') is split evenly across its width, so one wide
    box or many small boxes both work."""
    anchors = []
    for tb in row:
        s = tb["text"].strip()
        for t in _TOKENS: s = s.replace(t, " ")
        toks = [w for w in s.split() if w]
        if not toks: continue
        lx = (tb["l"]-minL)*scale; w = tb["w"]*scale; k = len(toks)
        for j, tok in enumerate(toks):
            anchors.append(((lx + w*(j+0.5)/k), tok))
    anchors.sort(key=lambda a: a[0])
    return anchors

def _lane_names_multi(rows, centres, minL, scale):
    """One composite lane name per lane, joining the header rows top to bottom
    (e.g. '24HPI JC1'). Labels in each row are assigned to lanes left to right by
    order, not by nearest position, so uneven real lane spacing cannot double-count
    one label and skip another: a row with as many labels as lanes maps one to one,
    and a coarser row (e.g. 5 time points over 10 lanes) spreads each label evenly."""
    N = len(centres)
    order = sorted(range(N), key=lambda i: centres[i])   # lanes left to right
    per_row = []
    for r in rows:
        toks = [t for _, t in _row_anchors(r, minL, scale)]   # already sorted by x
        if not toks: continue
        k = len(toks)
        lab = [""]*N
        for pos in range(N):
            lab[order[pos]] = toks[pos] if k == N else toks[min(k-1, pos*k//N)]
        per_row.append(lab)
    return [" ".join(lab[i] for lab in per_row if lab[i]) for i in range(N)]

def _lane_centres(gray_inv, ctrl_box, n_hint):
    """Lane centres from the loading-control strip, placed on the control's own bands
    so the dividers fall in the gaps between bands, not across them. The column profile
    is taken over the band rows only (not the whole strip, whose membrane mottling adds
    spurious peaks) and smoothed by about half the expected lane pitch, so each band is a
    single hump and a band read as a doublet cannot split into two lanes. The target is
    then quantified at these same control positions, which aligns it to the control and,
    where the target carries an extra lane the control does not, drops it."""
    x0, y0, x1, y1 = ctrl_box; W = gray_inv.shape[1]
    strip = gray_inv[y0:y1, :]
    # restrict to the dark band stripe, so membrane background does not add peaks
    if strip.shape[0] > 3:
        rmean = uniform_filter1d(strip.mean(1), 3)
        if rmean.max() > 0:
            rows = np.where(rmean > 0.45 * rmean.max())[0]
            if rows.size: strip = strip[rows.min():rows.max() + 1, :]
    raw = strip.sum(0).astype(float)
    if n_hint and n_hint >= 2:
        pitch = W / float(n_hint)
        prof = uniform_filter1d(raw, max(5, int(pitch * 0.5)))
        base = max(prof.max(), 1e-9); dist = max(3, int(pitch * 0.55))
        pk = None
        for frac in np.linspace(0.14, 0.004, 40):
            cand, props = find_peaks(prof, distance=dist, prominence=frac * base)
            if len(cand) >= n_hint:
                pk = np.sort(cand[np.argsort(props["prominences"])[-n_hint:]]); break
        if pk is None:
            cand, props = find_peaks(prof, distance=dist)
            pk = np.sort(cand[np.argsort(props["prominences"])[-n_hint:]]) if len(cand) >= n_hint else cand
        c = [float(x) for x in pk]
        if len(c) == n_hint: return c
        if len(c) >= 2: return lattice(c[0], c[-1], n_hint)
        return lattice(int(W * 0.1), int(W * 0.9), n_hint)
    # no lane count known: keep the stable-count peak behaviour
    prof = uniform_filter1d(raw, 7)
    dist = max(5, int(W * 0.02)); base = max(prof.max(), 1e-9)
    pk, _ = find_peaks(prof, distance=dist, prominence=0.08 * base)
    return [float(x) for x in pk]

def cmd_auto(a):
    Presentation = _need_pptx()
    prs = Presentation(a.pptx)
    best = max(prs.slides, key=lambda s: len(_collect(s)[0]))
    pics, texts = _collect(best)
    if not pics: sys.exit("no pictures found on any slide")
    pics = sorted(pics, key=lambda r: r["t"])
    os.makedirs(a.out, exist_ok=True)
    canvas, boxes, (_cscale, _cminL, _cminT) = _compose(pics)
    canvas.save(os.path.join(a.out, "composed.png"))
    gray_inv = 255.0 - np.array(canvas.convert("L"), float)
    names = [_row_label(p, texts, k) for k, p in enumerate(pics)]
    seen = {}
    for i, nm in enumerate(names):
        if nm in seen: seen[nm] += 1; names[i] = f"{nm}_{seen[nm]}"
        else: seen[nm] = 1
    ctrl = None
    if a.control: ctrl = next((n for n in names if n.lower() == a.control.lower()), None)
    if ctrl is None: ctrl = next((n for n in names if any(c in n.lower() for c in CONTROL_NAMES)), None)
    if ctrl is None:
        ci = max(range(len(boxes)), key=lambda k: gray_inv[boxes[k][1]:boxes[k][3], :].sum()); ctrl = names[ci]
        print(f"note: no loading-control name recognised; using the strongest row '{ctrl}'. Pass --control to set it.")
    ctrl_box = boxes[names.index(ctrl)]
    if a.lanes:
        lnames = [w.strip() for w in a.lanes.split(",") if w.strip()]
        centres = _lane_centres(gray_inv, ctrl_box, len(lnames) or None)
    else:
        rows = _header_rows(texts, pics[0]["t"])
        n_hint = len(_row_anchors(rows[-1], _cminL, _cscale)) if rows else None
        centres = _lane_centres(gray_inv, ctrl_box, n_hint)
        if rows and centres:
            lnames = _lane_names_multi(rows, centres, _cminL, _cscale)
        else:
            lnames = _lane_names(texts, pics[0]["t"])
    if not lnames:
        lnames = [f"L{i+1}" for i in range(len(centres))]
        print(f"note: no lane names found on the slide; naming lanes {lnames}. Pass --lanes to set them.")
    if len(centres) != len(lnames):
        centres = lattice(centres[0], centres[-1], len(lnames)) if len(centres) >= 2 \
                  else lattice(int(gray_inv.shape[1]*0.12), int(gray_inv.shape[1]*0.9), len(lnames))
    # repeated lane names (48,60,48,60...) must be made unique so a reference lane and
    # the per-lane sheets stay unambiguous
    lseen = {}
    for i, l in enumerate(lnames):
        if l in lseen: lseen[l] += 1; lnames[i] = f"{l}#{lseen[l]}"
        else: lseen[l] = 1
    ref = a.ref if a.ref in lnames else lnames[0]
    strips = {names[k]: [boxes[k][0], boxes[k][2], boxes[k][1]+2, boxes[k][3]-2] for k in range(len(pics))}
    title = os.path.splitext(os.path.basename(a.pptx))[0]
    cfg = {"panels": {title: {"title": title, "image": "composed.png", "group": title,
        "strips": strips, "lanes": [[lnames[i], centres[i]] for i in range(len(lnames))],
        "control": ctrl, "refine": True,
        "metrics": [{"name": f"{s} / {ctrl}, fold over {ref}", "num": s, "den": ctrl, "ref": [ref]}
                    for s in names if s != ctrl]}}}
    cfg_path = os.path.join(a.out, "western_cfg.json"); json.dump(cfg, open(cfg_path, "w"), indent=1)
    print(f"rows: {names}\nloading control: {ctrl}\nlanes ({len(lnames)}): {lnames}   reference: {ref}")
    print("running analysis ...")
    class NS: pass
    ns = NS(); ns.config = cfg_path; ns.out = a.out; cmd_run(ns)
    print(f"\nOpen {os.path.join(a.out, 'check_'+title+'.png')} to confirm the rows and lanes, "
          f"and {os.path.join(a.out, 'Quant_PrismReady.xlsx')} for the numbers.")

def _snum(label):
    """The S-number on a label (the membrane/plot id). Kept for reference and for
    grouping replicates, never shown on the graph."""
    m = re.search(r"(?i)\bS\d{2,3}\b", label or "")
    return m.group(0).upper() if m else ""

def _header_tokens(texts, top_pic_t):
    """All lane-header tokens above the block, read top row then bottom row, so a lane
    description written over two rows (group names above, timepoints below) is recovered
    in order whether it is one text box or two."""
    IN = 914400.0
    above = [t for t in texts if 0 < top_pic_t - _centre(t)[1] < 1.5*IN
             and not _is_date_kda(t["text"]) and not _is_caption(t["text"])]
    above.sort(key=lambda t: (_centre(t)[1], _centre(t)[0]))
    toks = []
    for t in above:
        toks += " ".join(t["text"].split()).split()
    return toks

def _expand_header(tokens, n):
    """Turn a grouped two-row lane header into one logical name per lane. Group names
    (M24, D1..D4, Mock, Cytosol, ...) come first, the repeating timepoints (24 48 60)
    after; each multi-timepoint group (D1..) is expanded to D1-24, D1-48, D1-60, while a
    single-point group (a Mock) stays as one lane. Returns names only if the count matches
    the lanes found on the blot, so a wrong guess is never forced."""
    toks = [t for t in tokens if t]
    grp = [t for t in toks if re.fullmatch(r"(?i)M\d*|D\d+|Mock|EV|Nt|NS\d|CP|CCCP|Cytosol|Nucleus|Nuclear", t)]
    times = [t for t in toks if re.fullmatch(r"\d{1,3}", t)]
    multi = [g for g in grp if re.fullmatch(r"(?i)D\d+", g)]
    if multi and times and len(times) % len(multi) == 0:
        per = len(times) // len(multi); tb = times[:per]; out = []
        for g in grp:
            if re.fullmatch(r"(?i)D\d+", g): out += ["%s-%s" % (g, t) for t in tb]
            else: out.append(g)
        if len(out) == n: return out
    if grp and len(grp) == n: return grp
    return None

def _x_blocks(pics):
    """Group pictures whose horizontal spans overlap into blocks, so two experiments
    placed side by side on one slide are read as two, not merged into one."""
    order = sorted(range(len(pics)), key=lambda i: pics[i]["l"])
    blocks = []
    for i in order:
        l, r = pics[i]["l"], pics[i]["l"] + pics[i]["w"]
        for b in blocks:
            bl = min(pics[j]["l"] for j in b); br = max(pics[j]["l"]+pics[j]["w"] for j in b)
            if min(r, br) - max(l, bl) > 0.4*min(r-l, br-bl):
                b.append(i); break
        else:
            blocks.append([i])
    return [sorted(b, key=lambda j: pics[j]["t"]) for b in blocks]


_LANE_RE = r"(?i)(M\d*|D\d+|\d{1,3}|Mock|CCCP|Nig|Nt|EV|NS\d|CP|Cur|Baf|Cyto\w*|Nucle\w*|XAV|CHIR|iCRT\d*|sh\w+)"

def _is_header_text(text):
    """A text box made mostly of lane tokens (Mock, D1, M24, 24, 48 ...) is a lane header."""
    toks = " ".join(text.split()).split()
    if not toks: return False
    lane_like = sum(1 for w in toks if re.fullmatch(_LANE_RE, w))
    if len(toks) == 1: return bool(re.fullmatch(_LANE_RE, toks[0])) and not toks[0].isdigit()
    return lane_like >= max(2, 0.6*len(toks))

def _blocks_2d(pics, texts):
    """Split a slide into blocks both ways. Pictures whose horizontal spans overlap form a
    column; inside a column a new block starts wherever a lane header sits between two
    pictures (or there is a clear gap, or a target strip follows a loading control), so blocks placed side by side AND blocks stacked
    one under the other, each with its own header, are read as separate experiments."""
    IN = 914400.0; out = []
    for xb in _x_blocks(pics):
        bl = min(pics[j]["l"] for j in xb); br = max(pics[j]["l"]+pics[j]["w"] for j in xb)
        cur = [xb[0]]
        for a_, b_ in zip(xb, xb[1:]):
            p, q = pics[a_], pics[b_]; pb = p["t"]+p["h"]
            hdr = [t for t in texts if bl <= _centre(t)[0] <= br and pb-0.05*IN < _centre(t)[1] < q["t"]
                   and _is_header_text(t["text"]) and not _is_label_junk(t["text"])]
            gap = q["t"] - pb
            # a block ends after its loading control: a target strip that follows a control
            # after a visible gap starts the next block (an infection marker may follow a control)
            pn = _protein_name(_nearest_text(p, texts).splitlines()[0] if _nearest_text(p, texts) else "").lower()
            qn = _protein_name(_nearest_text(q, texts).splitlines()[0] if _nearest_text(q, texts) else "").lower()
            isc = lambda n: any(c in n for c in CONTROL_NAMES)
            isi = lambda n: bool(re.search(r"(?i)\bns\d|\bprm\b|\bpre-?m", n))
            after_ctrl = isc(pn) and qn and not isc(qn) and not isi(qn) and gap > 0.2*IN
            if hdr or gap > 0.30*IN or after_ctrl: out.append(cur); cur = [b_]
            else: cur.append(b_)
        out.append(cur)
    return out

def _own_texts(blocks, pics, texts):
    """Give every text box to one block only (the nearest), so a neighbouring block's
    labels and headers are never read as this block's. Lane-header text goes to the block
    just below it. Text farther than 3 in sideways or 1.5 in vertically from every block
    lies outside the blocks and is not read."""
    IN = 914400.0; ext = []
    for b in blocks:
        ps = [pics[j] for j in b]
        ext.append((min(p["l"] for p in ps), max(p["l"]+p["w"] for p in ps),
                    min(p["t"] for p in ps), max(p["t"]+p["h"] for p in ps)))
    own = [[] for _ in blocks]
    for t in texts:
        cx, cy = _centre(t); hd = _is_header_text(t["text"])
        best = None; bd = None
        for k, (l, r, tp, bt) in enumerate(ext):
            dx = max(l-cx, 0, cx-r); dy = max(tp-cy, 0, cy-bt)
            if dx > 3*IN or dy > 1.5*IN: continue
            if hd and l-0.3*IN <= cx <= r+0.3*IN and cy > tp+0.1*IN: continue   # header must sit above the block
            d = dx + 2*dy
            if best is None or d < bd: best, bd = k, d
        if best is not None: own[best].append(t)
    return own

def _universal_deck(prs, out):
    """Fallback for flattened figures (one image with blots fused, or a single blot).
    Splits each picture into panels by its box borders, detects lanes once (they line up
    across panels), quantifies each lane by integrated density, and normalises each panel
    to the bottom panel (assumed loading control). Labels are positional; the user maps names."""
    import io, os, numpy as np
    from PIL import Image, ImageDraw
    from scipy.ndimage import gaussian_filter1d
    from scipy.signal import find_peaks
    from openpyxl import Workbook
    os.makedirs(out, exist_ok=True)
    def load_white(blob):
        im = Image.open(io.BytesIO(blob)).convert("RGBA")
        bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
        return np.asarray(Image.alpha_composite(bg, im).convert("L"), float)
    def longest(b):
        best = cur = 0
        for v in b:
            cur = cur + 1 if v else 0
            if cur > best: best = cur
        return best
    def runs_true(b):
        o = []; s = None
        for i, v in enumerate(list(b) + [False]):
            if v and s is None: s = i
            if not v and s is not None: o.append((s, i)); s = None
        return o
    rows = []
    sidx = 0
    for slide in prs.slides:
        sidx += 1; iidx = 0
        for sh in slide.shapes:
            if sh.shape_type != 13: continue
            iidx += 1
            try: g = load_white(sh.image.blob)
            except Exception: continue
            H, W = g.shape
            mem = (g > 120) & (g < 245); xs = np.where(mem.mean(0) > 0.12)[0]
            if len(xs) < 5:
                xs = np.where((g < 245).mean(0) > 0.2)[0]
            x0, x1 = (int(xs.min()), int(xs.max())) if len(xs) >= 2 else (0, W); bw = max(1, x1 - x0)
            dark = g[:, x0:x1] < 110
            hrun = np.array([longest(dark[r]) for r in range(H)])
            bb = runs_true(hrun > 0.6 * bw)
            panels = []
            for k in range(len(bb) - 1):
                y0, y1 = bb[k][1], bb[k + 1][0]
                if y1 - y0 < 8: continue
                if (g[y0:y1, x0:x1] < 120).mean() > 0.015: panels.append((bb[k][0], bb[k + 1][1]))
            if not panels: panels = [(0, H)]
            # count lanes from the loading-control (bottom) panel: it is loaded evenly, so
            # every lane shows one comparable band. The summed profile over-counts because
            # strong target bands (present in only some lanes) add spurious weak peaks.
            cy0, cy1 = panels[-1]
            csub = g[cy0:cy1, x0:x1]; cbg = np.median(csub[csub > 120]) if (csub > 120).any() else 200
            prof = gaussian_filter1d(np.clip(cbg - csub, 0, None).sum(0), 2)
            pk = list(find_peaks(prof, distance=max(6, bw // 16), prominence=prof.max() * 0.05)[0]) if prof.max() > 0 else []
            if len(pk) < 2:          # control panel unexpectedly flat: fall back to the summed profile
                acc = np.zeros(bw)
                for (y0, y1) in panels:
                    sub = g[y0:y1, x0:x1]; bgv = np.median(sub[sub > 120]) if (sub > 120).any() else 200
                    acc += np.clip(bgv - sub, 0, None).sum(0)
                prof = gaussian_filter1d(acc, 2)
                pk = list(find_peaks(prof, distance=max(6, bw // 16), prominence=prof.max() * 0.05)[0]) if prof.max() > 0 else []
            if len(pk) < 1: pk = [bw // 2]
            # lane boundaries at the valleys of the profile (valley to valley), so each box
            # tightly bounds one lane: no fixed half-width, no overlap, no neighbour band leak
            bnds = []
            for i, p in enumerate(pk):
                lo_e = 0 if i == 0 else pk[i - 1]
                hi_e = bw - 1 if i == len(pk) - 1 else pk[i + 1]
                lo = lo_e + int(np.argmin(prof[lo_e:p + 1])) if p > lo_e else lo_e
                hi = p + int(np.argmin(prof[p:hi_e + 1])) if hi_e > p else hi_e
                bnds.append((x0 + lo, x0 + hi))
            cen = [x0 + int(p) for p in pk]
            ov = Image.open(io.BytesIO(sh.image.blob)).convert("RGBA")
            ov = Image.alpha_composite(Image.new("RGBA", ov.size, (255,) * 4), ov).convert("RGB")
            d = ImageDraw.Draw(ov); panel_ints = []
            for (y0, y1) in panels:
                d.rectangle([x0, y0, x1, y1], outline=(255, 0, 0), width=2)
                blk = g[y0:y1, x0:x1]; bgv = np.median(blk[blk > 120]) if (blk > 120).any() else 200
                ints = []
                for (lx0, lx1) in bnds:
                    ints.append(float(np.clip(bgv - g[y0:y1, lx0:lx1], 0, None).sum()))
                    d.rectangle([lx0, y0, lx1, y1], outline=(0, 160, 0), width=1)
                panel_ints.append(ints)
            ovn = "overlay_slide%d_img%d.png" % (sidx, iidx); ov.save(os.path.join(out, ovn))
            rows.append((sidx, iidx, cen, panel_ints, ovn))
    from openpyxl.chart import BarChart, Reference
    wb = Workbook(); tidy = wb.active; tidy.title = "Quant (tidy)"
    tidy.append(["Slide", "Image", "Panel (top=1)", "Lane", "Integrated density", "Normalised to bottom panel"])
    for (sidx, iidx, cen, panel_ints, ovn) in rows:
        nb = len(panel_ints); nl = len(cen); bottom = panel_ints[-1] if nb else None
        for pi, ints in enumerate(panel_ints, 1):
            for li, val in enumerate(ints, 1):
                nm = (val / bottom[li - 1]) if (nb >= 2 and bottom and li - 1 < len(bottom) and bottom[li - 1] > 0) else ""
                tidy.append([sidx, iidx, pi, "L%d" % li, round(val, 1), round(nm, 3) if nm != "" else ""])
        # one sheet per picture with EDITABLE native Excel charts (rename the Panel/Lane
        # cells and the legend + axis categories update; double-click titles/axes to edit)
        if nb == 0 or nl == 0: continue
        ws = wb.create_sheet(title=("slide%d_%d" % (sidx, iidx))[:31])
        ws.append(["Lane"] + ["Panel %d%s" % (pi + 1, " (control)" if pi == nb - 1 else "") for pi in range(nb)])
        for li in range(nl):
            ws.append(["L%d" % (li + 1)] + [round(panel_ints[pi][li], 1) for pi in range(nb)])
        raw_last = 1 + nl
        c1 = BarChart(); c1.type = "col"; c1.title = "Raw integrated density"
        c1.x_axis.title = "Lane"; c1.y_axis.title = "Integrated density"; c1.height = 8; c1.width = 16
        c1.add_data(Reference(ws, min_col=2, max_col=1 + nb, min_row=1, max_row=raw_last), titles_from_data=True)
        c1.set_categories(Reference(ws, min_col=1, min_row=2, max_row=raw_last))
        ws.add_chart(c1, "A%d" % (raw_last + 2))
        if nb >= 2:
            n0 = raw_last + 20
            ws.cell(row=n0, column=1, value="Lane")
            for pi in range(nb - 1): ws.cell(row=n0, column=2 + pi, value="Panel %d" % (pi + 1))
            for li in range(nl):
                ws.cell(row=n0 + 1 + li, column=1, value="L%d" % (li + 1))
                for pi in range(nb - 1):
                    ws.cell(row=n0 + 1 + li, column=2 + pi, value=round((panel_ints[pi][li] / bottom[li]) if bottom[li] > 0 else 0, 3))
            c2 = BarChart(); c2.type = "col"; c2.title = "Normalised to loading control"
            c2.x_axis.title = "Lane"; c2.y_axis.title = "fold / control"; c2.height = 8; c2.width = 16
            c2.add_data(Reference(ws, min_col=2, max_col=1 + (nb - 1), min_row=n0, max_row=n0 + nl), titles_from_data=True)
            c2.set_categories(Reference(ws, min_col=1, min_row=n0 + 1, max_row=n0 + nl))
            ws.add_chart(c2, "A%d" % (n0 + nl + 2))
    wb.save(os.path.join(out, "Universal_Quant_PrismReady.xlsx"))
    # bar graphs: per-panel raw integrated density, plus normalised-to-loading-control
    graphs = []
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        for (sidx, iidx, cen, panel_ints, ovn) in rows:
            nb = len(panel_ints); nlane = len(cen)
            if nb == 0 or nlane == 0: continue
            lanes = ["L%d" % (i + 1) for i in range(nlane)]
            bottom = panel_ints[-1]
            nrows = nb + (1 if nb >= 2 else 0)
            fig, axes = plt.subplots(nrows, 1, figsize=(max(5.0, nlane * 0.8), 2.1 * nrows), squeeze=False)
            x = list(range(nlane))
            for pi in range(nb):
                ax = axes[pi][0]
                ax.bar(x, panel_ints[pi], color="#333333")
                ax.set_title("Panel %d%s  (raw integrated density)" % (pi + 1, " - loading control" if pi == nb - 1 else ""), fontsize=9)
                ax.set_xticks(x); ax.set_xticklabels(lanes, fontsize=8); ax.set_ylabel("density", fontsize=8)
            if nb >= 2:
                ax = axes[nb][0]; width = 0.8 / (nb - 1)
                for pi in range(nb - 1):
                    norm = [(panel_ints[pi][li] / bottom[li]) if bottom[li] > 0 else 0 for li in range(nlane)]
                    ax.bar([xx + pi * width for xx in x], norm, width=width, label="Panel %d" % (pi + 1))
                ax.set_title("Normalised to loading control (bottom panel)", fontsize=9)
                ax.set_xticks([xx + (0.4 - width / 2) for xx in x]); ax.set_xticklabels(lanes, fontsize=8)
                ax.set_ylabel("fold / control", fontsize=8); ax.legend(fontsize=7, ncol=min(nb - 1, 4))
            fig.tight_layout()
            gname = "graph_slide%d_img%d.png" % (sidx, iidx)
            fig.savefig(os.path.join(out, gname), dpi=150); plt.close(fig); graphs.append(gname)
    except Exception:
        pass
    # editable PowerPoint with native charts (same builder as the normal pipeline)
    try:
        uspecs = []
        for (sidx, iidx, cen, panel_ints, ovn) in rows:
            nb = len(panel_ints); nl = len(cen)
            if nb == 0 or nl == 0: continue
            lanes = ["L%d" % (i + 1) for i in range(nl)]; bottom = panel_ints[-1]
            if nb >= 2:
                mets = [{"name": "Panel %d, fold over loading control" % (pi + 1), "cats": lanes,
                         "vals": [(panel_ints[pi][li] / bottom[li]) if bottom[li] > 0 else 0 for li in range(nl)],
                         "err": None, "ytitle": "fold / control"} for pi in range(nb - 1)]
            else:
                mets = [{"name": "Panel %d, raw density" % (pi + 1), "cats": lanes,
                         "vals": [panel_ints[pi][li] for li in range(nl)], "err": None, "ytitle": "density"} for pi in range(nb)]
            uspecs.append({"title": "Slide %d image %d" % (sidx, iidx), "crop": os.path.join(out, ovn), "metrics": mets})
        pp = _build_editable_pptx(out, uspecs)
        if pp: print("Editable figures (PowerPoint, native charts): %s" % pp)
    except Exception:
        pass
    with open(os.path.join(out, "universal_report.txt"), "w") as fh:
        fh.write("Universal blot quantification (flattened-figure mode)\n\n")
        fh.write("Each picture was split into panels by its box borders; lanes were detected once\n")
        fh.write("because they line up across the stacked blots. Labels are positional:\n")
        fh.write("  Panel 1 = top blot, the bottom panel is taken as the loading control for normalisation.\n")
        fh.write("  Lanes L1..Ln run left to right. Rename these to your proteins and sample names.\n")
        fh.write("Open each overlay_*.png to check the detected panels (red) and lanes (green).\n\n")
        for (sidx, iidx, cen, panel_ints, ovn) in rows:
            fh.write("slide %d image %d: %d panel(s), %d lane(s)  ->  %s\n" % (sidx, iidx, len(panel_ints), len(cen), ovn))
    print("Done (universal mode). Workbook: %s" % os.path.join(out, "Universal_Quant_PrismReady.xlsx"))
    if graphs: print("Bar graphs: %s" % ", ".join(graphs))
    print("Check the overlay_*.png files to verify the detected panels and lanes.")

def cmd_deck(a):
    """Read a whole PowerPoint deck as prepared: on each slide, every block of two or
    more blot pictures stacked under a shared lane header is one experiment (two blocks
    side by side are two experiments). Each strip is named by the text box beside it and
    quantified against the loading control on that block; a saturated Actin or GapdH is
    preferred. Nothing is cropped or moved by hand."""
    Presentation = _need_pptx()
    IN = 914400.0
    prs = Presentation(a.pptx); os.makedirs(a.out, exist_ok=True)
    panels = {}; used = {}
    for sidx, slide in enumerate(prs.slides, 1):
        allpics, texts = _collect(slide)
        if len(allpics) < 2: continue
        blocks = _blocks_2d(allpics, texts)
        owned = _own_texts(blocks, allpics, texts)
        # name and S-number of every strip on the slide, used to lend a control to a block that has none
        _nm = {}; _sn = {}
        for j, pc in enumerate(allpics):
            lt = _nearest_text(pc, texts)
            _nm[j] = _protein_name(lt.splitlines()[0] if lt else "").lower(); _sn[j] = _snum(lt)
        _isctl = lambda j: any(c in _nm[j] for c in CONTROL_NAMES)
        borrowed = {}
        for bi, block in enumerate(blocks):
            if any(_isctl(j) for j in block): continue
            bl_ = min(allpics[j]["l"] for j in block); br_ = max(allpics[j]["l"]+allpics[j]["w"] for j in block)
            bt_ = min(allpics[j]["t"] for j in block); bb_ = max(allpics[j]["t"]+allpics[j]["h"] for j in block)
            mine = set(_sn[j] for j in block if _sn[j])
            best = None
            for ob, oblock in enumerate(blocks):
                if ob == bi: continue
                for j in oblock:
                    if not _isctl(j): continue
                    pc = allpics[j]
                    ov = min(br_, pc["l"]+pc["w"]) - max(bl_, pc["l"])
                    if ov < 0.5*min(br_-bl_, pc["w"]): continue          # same column only
                    # same gel width and left edge as the block's strips, so the lanes line up
                    if not any(abs(pc["w"]/float(allpics[k]["w"]) - 1) < 0.12 and abs(pc["l"]-allpics[k]["l"]) < 0.25*914400
                               for k in block): continue
                    dist = max(pc["t"]-bb_, bt_-(pc["t"]+pc["h"]), 0)
                    key = (0 if _sn[j] in mine else 1, dist)
                    if best is None or key < best[0]: best = (key, j, ob)
            if best:
                borrowed[bi] = best
                block[:] = sorted(block + [best[1]], key=lambda j: allpics[j]["t"])
        for bi, block in enumerate(blocks):
            pics = [allpics[j] for j in block]
            if len(pics) < 2: continue
            bl = min(p["l"] for p in pics); br = max(p["l"]+p["w"] for p in pics)
            own_tx = owned[bi] + ([t for t in owned[borrowed[bi][2]] if not _is_header_text(t["text"])] if bi in borrowed else [])
            lab_tx = [t for t in own_tx if not (_is_header_text(t["text"]) and bl <= _centre(t)[0] <= br)]
            claimed = set(_nearest_text(p, lab_tx) for p in pics)
            hdr_tx = [t for t in own_tx if t["text"] not in claimed]
            canvas, boxes, (scale, minL, minT) = _compose(pics)
            snums = re.findall(r"(?i)\bS\d{2,3}\b", " ".join(t["text"] for t in lab_tx))
            title = (max(set(snums), key=snums.count).upper() if snums else "slide%d" % sidx)
            used[title] = used.get(title, 0) + 1
            if used[title] > 1: title = "%s_%d" % (title, used[title])
            img_rel = "composed_%s.png" % title; canvas.save(os.path.join(a.out, img_rel))
            gray_inv = 255.0 - np.array(canvas.convert("L"), float)
            full = [_nearest_text(p, lab_tx) for p in pics]
            base = [_protein_name(fl.splitlines()[0] if fl else "") for fl in full]
            expo = [_exposure(fl) for fl in full]
            snum = [_snum(fl) for fl in full]
            disp = []; seen = {}
            for i in range(len(pics)):
                nm = ("%s %s" % (base[i], expo[i])).strip() if expo[i] else base[i]
                if snum[i]: nm = "%s %s" % (nm, snum[i])
                if nm in seen: seen[nm] += 1; nm = "%s#%d" % (nm, seen[nm])
                else: seen[nm] = 1
                disp.append(nm)
            ctrl = _pick_control(list(zip(disp, full)), a.control)
            has_ctrl = ctrl is not None
            if not has_ctrl:
                ck = max(range(len(boxes)), key=lambda k: gray_inv[boxes[k][1]:boxes[k][3], :].sum()); ctrl = disp[ck]
            ck = disp.index(ctrl); ctrl_box = boxes[ck]; ctrl_base = base[ck] or "control"
            centres = _control_lanes(gray_inv, ctrl_box)
            if not centres: continue
            if bi in borrowed and has_ctrl:
                # a lent control is used only if the target strips show the same number of lanes
                tk = [k for k in range(len(pics)) if k != ck and not any(c in base[k].lower() for c in CONTROL_NAMES)]
                if tk:
                    kk = max(tk, key=lambda k: gray_inv[boxes[k][1]:boxes[k][3], boxes[k][0]:boxes[k][2]].sum())
                    ct = _control_lanes(gray_inv, boxes[kk])
                    if ct and abs(len(ct) - len(centres)) > 1:
                        has_ctrl = False; centres = ct; borrowed.pop(bi)
                        ctrl = disp[kk]
            # lane names: first try the logical multi-row expansion, then the older row reader
            hdr_tx = [t for t in hdr_tx if _is_header_text(t["text"])]
            lnames = _expand_header(_header_tokens(hdr_tx, pics[0]["t"]), len(centres))
            if not lnames:
                hdr = [t for t in hdr_tx if 0 < (pics[0]["t"] - _centre(t)[1]) < 1.5*IN
                       and not _is_date_kda(t["text"]) and not _is_caption(t["text"])]
                rows = _header_rows(hdr, pics[0]["t"])
                lnames = _lane_names_multi(rows, centres, minL, scale) if (rows and centres) else _lane_names(hdr, pics[0]["t"])
            if lnames and len(lnames) != len(centres):
                lnames = _reconcile_lanes(lnames, len(centres))   # tolerate a 13-vs-14 mismatch using the lane convention
            if not lnames: lnames = ["L%d" % (i+1) for i in range(len(centres))]
            ls = {}
            for i, l in enumerate(lnames):
                if l in ls: ls[l] += 1; lnames[i] = "%s#%d" % (l, ls[l])
                else: ls[l] = 1
            ref = a.ref if (a.ref and a.ref in lnames) else lnames[0]
            strip_box = {disp[k]: [boxes[k][0], boxes[k][2], boxes[k][1]+2, boxes[k][3]-2] for k in range(len(pics))}
            lanes = [[lnames[i], centres[i]] for i in range(len(lnames))]
            # group target strips by protein; replicates are separate membranes (S-numbers) if
            # there are two or more, otherwise the different exposures of the one membrane
            targets = [k for k in range(len(pics)) if k != ck and base[k] and base[k].lower() != "unlabeled"
                       and base[k].lower() != ctrl_base.lower()
                       and not any(c in base[k].lower() for c in CONTROL_NAMES)]
            byprot = {}; _canonmap = {}
            for k in targets:
                _ck = _canon_key(base[k]); _canonmap.setdefault(_ck, base[k]); byprot.setdefault(_ck, []).append(k)
            RANK = {"SE": 0, "ME": 1, "LE": 2, "HE": 3, "OE": 4, "HiExpo": 4, "": 2}
            emitted = []
            for _ckey, idxs in byprot.items():
                prot = _canonmap[_ckey]
                mem = {}
                for k in idxs: mem.setdefault(snum[k] or "m%d" % k, []).append(k)
                reps = [sorted(v, key=lambda k: RANK.get(expo[k] or "", 2))[0] for v in mem.values()] \
                       if len(mem) >= 2 else idxs
                for ri, k in enumerate(sorted(reps), 1):
                    tgt = disp[k]; pname = re.sub(r'[\\/:*?"<>|]', "-", "%s__%s__r%d" % (title, prot, ri))
                    if has_ctrl:
                        metric = {"name": "%s / %s, fold over %s" % (prot, ctrl_base, ref), "num": tgt, "den": ctrl, "ref": [ref]}
                        pstrips = {tgt: strip_box[tgt], ctrl: strip_box[ctrl]}
                    else:
                        metric = {"name": "%s, fold over %s" % (prot, ref), "num": tgt, "ref": [ref]}
                        pstrips = {tgt: strip_box[tgt]}
                    panels[pname] = {"title": ("%s %s %s" % (prot, snum[k] or "", expo[k] or "")).strip(),
                                     "image": img_rel, "group": "%s::%s" % (title, prot), "strips": pstrips,
                                     "lanes": lanes, "control": ctrl if has_ctrl else None,
                                     "refine": has_ctrl, "metrics": [metric]}
                    emitted.append(panels[pname]["title"])
            print("[%s] control=%s  lanes(%d)=%s\n        quantified: %s" % (title, (ctrl + (" (borrowed from the %s block, %s)" % ("same-S-number" if borrowed[bi][0][0]==0 else "nearest", "same column") if bi in borrowed else "")) if has_ctrl else "no control with matching lanes (not normalised)", len(lnames), lnames, emitted))
    if not panels:
        return _universal_deck(prs, a.out)
    cfg_path = os.path.join(a.out, "deck_cfg.json"); json.dump({"panels": panels}, open(cfg_path, "w"), indent=1)
    print("\nreading %d experiments from the deck ..." % len(panels))
    class NS: pass
    ns = NS(); ns.config = cfg_path; ns.out = a.out; cmd_run(ns)
    print("\nDone. Workbook: %s" % os.path.join(a.out, "Quant_PrismReady.xlsx"))

def cmd_single(a):
    """Quantify one blot strip image (one antibody, lanes across), on its own or
    against a separate loading-control strip image with the same lanes. The two
    strips are stacked into one image and run through the ordinary machinery."""
    tim = Image.open(a.image).convert("RGB")
    name = a.name or os.path.splitext(os.path.basename(a.image))[0]
    lanes = [x.strip() for x in a.lanes.split(",")] if a.lanes else None
    os.makedirs(a.out, exist_ok=True)
    pad = 10
    if a.control_image:
        cim = Image.open(a.control_image).convert("RGB")
        W = max(tim.width, cim.width)
        tim2 = tim.resize((W, round(tim.height*W/tim.width)))
        cim2 = cim.resize((W, round(cim.height*W/cim.width)))
        H = tim2.height + pad + cim2.height
        canvas = Image.new("RGB", (W, H), (255, 255, 255))
        canvas.paste(tim2, (0, 0)); canvas.paste(cim2, (0, tim2.height+pad))
        tbox = [1, W-1, 2, tim2.height-2]
        cbox = [1, W-1, tim2.height+pad+2, H-2]
        ctrl_name = a.control_name or "Loading"
        strips = {name: tbox, ctrl_name: cbox}
        detect_box = cbox
    else:
        W = tim.width; canvas = tim.copy()
        tbox = [1, W-1, 2, tim.height-2]
        strips = {name: tbox}; ctrl_name = None; detect_box = tbox
    img_path = os.path.join(a.out, f"single_{name}.png"); canvas.save(img_path)
    gi = 255.0 - np.array(canvas.convert("L"), float)
    centres = _lane_centres(gi, detect_box, len(lanes) if lanes else None)
    if not lanes:
        lanes = [f"L{i+1}" for i in range(len(centres))]
        print(f"note: no --lanes given; naming lanes {lanes}")
    if len(centres) != len(lanes):
        centres = lattice(centres[0], centres[-1], len(lanes)) if len(centres) >= 2 \
                  else lattice(int(W*0.1), int(W*0.92), len(lanes))
    # unique lane labels (so repeated names like 48/60 can still be indexed)
    seen = {}
    for i, l in enumerate(lanes):
        if l in seen: seen[l] += 1; lanes[i] = f"{l}#{seen[l]}"
        else: seen[l] = 1
    ref = a.ref if (a.ref and a.ref in lanes) else lanes[0]
    metric = {"name": (f"{name} / {ctrl_name}" if ctrl_name else name) + f", fold over {ref}",
              "num": name, "ref": [ref]}
    if ctrl_name: metric["den"] = ctrl_name
    cfg = {"panels": {name: {"title": name, "image": f"single_{name}.png", "group": name,
        "strips": strips, "lanes": [[lanes[i], centres[i]] for i in range(len(lanes))],
        "control": ctrl_name, "refine": bool(ctrl_name), "metrics": [metric]}}}
    cfg_path = os.path.join(a.out, f"{name}_cfg.json"); json.dump(cfg, open(cfg_path, "w"), indent=1)
    print(f"blot: {name}   lanes ({len(lanes)}): {lanes}   control: {ctrl_name}   reference: {ref}")
    class NS: pass
    ns = NS(); ns.config = cfg_path; ns.out = a.out; cmd_run(ns)
    print(f"\nOpen {os.path.join(a.out, 'check_'+name+'.png')} to confirm the lanes.")

def _canon_key(name):
    """A canonical key for a protein name, so the same protein labelled differently across
    membranes groups as one (p-eIF2a / peIF2a / P-eIF2a -> peif2a), while a leading phospho
    (p) and a 'tot/total' are kept, so phospho and total forms stay apart."""
    t = (name or "").lower()
    for g, r in (("\u03b1","a"),("\u03b2","b"),("\u03b3","g"),("\u03ba","k"),("\u03b4","d")):
        t = t.replace(g, r)
    t = re.sub(r"\bphospho[- ]?", "p", t)
    t = re.sub(r"\btotal\b", "tot", t)
    t = re.sub(r"[^a-z0-9]", "", t)
    return t

def _reconcile_lanes(lnames, n):
    """Align a grouped lane header to the n lanes found when the two differ by a little,
    using the convention Mock then each serotype at its timepoints, with one or two extra
    Mock lanes possible at the end. A header one or two longer loses its last lane(s) (the
    trailing Mock that was cropped); one or two shorter gains trailing Mock lane(s); a gap
    of more than two is left unresolved so a wrong header is never forced onto the lanes."""
    d = len(lnames) - n
    if d == 0: return lnames
    if 0 < d <= 2: return lnames[:n]
    if -2 <= d < 0: return lnames + ["Mock_x%d" % (i + 1) for i in range(-d)]
    return None

def _fingerprint(pil, w=128, h=32):
    """A size- and contrast-normalised vector for a strip image, so two crops of the same
    membrane match regardless of scale or brightness."""
    g = np.asarray(pil.convert("L").resize((w, h)), float); g = g - g.mean(); s = g.std()
    return (g / s).ravel() if s > 1e-6 else g.ravel()

def cmd_dupscan(a):
    """Scan a figure deck (or compare two decks) for blot images that are near-duplicates,
    i.e. the same membrane presented under different names. Reuse of one blot for two
    proteins, or a panel submitted twice, shows as a high image correlation between strips
    with different labels. Writes duplicate_scan.csv and prints the flagged pairs."""
    import io
    Presentation = _need_pptx()
    files = [a.pptx] + ([a.other] if getattr(a, "other", None) else [])
    strips = []
    for f in files:
        prs = Presentation(f)
        for si, sl in enumerate(prs.slides, 1):
            pics, texts = _collect(sl)
            for p in pics:
                lab = _nearest_text(p, texts) or ""
                nm = " ".join((lab.splitlines()[0] if lab else "?").split())[:30]
                try: im = Image.open(io.BytesIO(p["shape"].image.blob))
                except Exception: continue
                strips.append({"file": os.path.basename(f), "slide": si, "name": nm, "fp": _fingerprint(im)})
    thr = getattr(a, "threshold", 0.95) or 0.95
    hits = []
    for i in range(len(strips)):
        for j in range(i + 1, len(strips)):
            A, B = strips[i], strips[j]
            if A["fp"].shape != B["fp"].shape: continue
            r = float(np.dot(A["fp"], B["fp"]) / A["fp"].size)
            if r >= thr: hits.append((r, A, B))
    hits.sort(key=lambda x: x[0], reverse=True)
    os.makedirs(a.out, exist_ok=True); out = os.path.join(a.out, "duplicate_scan.csv")
    with open(out, "w") as fh:
        fh.write("correlation,file_a,slide_a,label_a,file_b,slide_b,label_b\n")
        for r, A, B in hits:
            fh.write("%.4f,%s,%d,%s,%s,%d,%s\n" % (r, A["file"], A["slide"], A["name"], B["file"], B["slide"], B["name"]))
    print("scanned %d strips; %d near-duplicate pair(s) at r >= %.2f" % (len(strips), len(hits), thr))
    for r, A, B in hits[:20]:
        flag = "same label" if A["name"].lower() == B["name"].lower() else "DIFFERENT LABEL - check"
        print("  r=%.3f  '%s' (s%d)  vs  '%s' (s%d)  %s" % (r, A["name"], A["slide"], B["name"], B["slide"], flag))
    print("wrote %s" % out)

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sp = ap.add_subparsers(dest="cmd", required=True)
    e = sp.add_parser("extract"); e.add_argument("pptx"); e.add_argument("outdir"); e.set_defaults(f=cmd_extract)
    i = sp.add_parser("init"); i.add_argument("image"); i.add_argument("--lanes", type=int); i.add_argument("--out", default="config.json"); i.set_defaults(f=cmd_init)
    r = sp.add_parser("run"); r.add_argument("config"); r.add_argument("--out", default="results"); r.set_defaults(f=cmd_run)
    t = sp.add_parser("selftest"); t.add_argument("--out", default="selftest_out"); t.set_defaults(f=cmd_selftest)
    dk = sp.add_parser("deck"); dk.add_argument("pptx"); dk.add_argument("--out", default="deck_out"); dk.add_argument("--control", default=None); dk.add_argument("--ref", default=None); dk.set_defaults(f=cmd_deck)
    au = sp.add_parser("auto"); au.add_argument("pptx"); au.add_argument("--out", default="auto_out"); au.add_argument("--control", default=None); au.add_argument("--ref", default=None); au.add_argument("--lanes", default=None); au.set_defaults(f=cmd_auto)
    sg = sp.add_parser("single"); sg.add_argument("image"); sg.add_argument("--lanes", default=None); sg.add_argument("--control-image", dest="control_image", default=None); sg.add_argument("--control-name", dest="control_name", default=None); sg.add_argument("--ref", default=None); sg.add_argument("--name", default=None); sg.add_argument("--out", default="single_out"); sg.set_defaults(f=cmd_single)
    ds = sp.add_parser("dupscan"); ds.add_argument("pptx"); ds.add_argument("--other", default=None); ds.add_argument("--threshold", type=float, default=0.95); ds.add_argument("--out", default="dupscan_out"); ds.set_defaults(f=cmd_dupscan)
    a = ap.parse_args(); rc = a.f(a)
    if isinstance(rc, int) and rc: sys.exit(rc)
if __name__ == "__main__": main()
