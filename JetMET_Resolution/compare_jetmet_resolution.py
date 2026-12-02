#!/usr/bin/env python3
"""
Overlay nominal PF vs. timing PF jet and MET resolution.

Reads the histogram files written by plot_jetmet_resolution.py (one per PF
variant) and overlays them, one page per observable, with a timing/nominal
ratio panel underneath — same layout as Plotting/compare_qcd_ratio.py.

The PDF opens with the eight headline pages, in this order:
  1. jet (reco-gen)/gen, inclusive
  2. jet pT resolution, sigma(R)/median(R), vs. GenJet pT (eta-inclusive)
  3. PF MET
  4. Puppi MET
  5-6. MET_par and MET_perp, i.e. MET along and across the Z->mumu q_T
  7-8. width of MET_par and of MET_perp vs. q_T
Pages 5-8 use the first --met-types entry (PF by default).

A "Backup" divider follows, then the cross-checks behind them: median jet
response vs. GenJet pT (what the resolution divides by), the MET recoil
response vs. q_T, width of MET_perp vs. good primary vertices, the |eta|
slices requested with --eta-slices, and the decomposition pages of any further
--met-types. --core-only stops after the headline pages. Input files made
before the MET decomposition existed simply give fewer pages.

The relative resolution is only comparable between variants if their responses
agree, since a shifted response would move the denominator: the script checks
that per bin and prints a warning table when it does not hold. Mean and RMS per
variant are printed in the legend of the distribution pages, since for a
resolution study those numbers are the actual result and the shape is context.

Usage:
  python3 compare_jetmet_resolution.py \
      --nominal resolution_nominal.root \
      --timing  resolution_timing3ns.root \
      --labels  3ns \
      --output  resolution_nominal_vs_timing.pdf
"""

import argparse
import sys
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

COLORS = [ROOT.kRed, ROOT.kBlue, ROOT.kGreen + 2, ROOT.kMagenta + 1, ROOT.kOrange + 1]
# Every canvas, including the one that opens and closes the PDF, must share
# this size: the first page otherwise keeps the opening canvas's geometry and
# TLatex misplaces its subscripts ("p   T" instead of p_T).
CANVAS_W, CANVAS_H = 800, 700

# The inclusive distributions: (key, histogram name, x title, page title).
# MET is compared as reco MET itself, not reco - GenMET: GenMET is ~0 in this
# sample (Z->ee/mumu, no prompt neutrinos — mean 0.29 GeV, 91% of events below
# 1 GeV), so the subtraction shifted the distribution by under a GeV and only
# made the axis harder to read. h_pf_met_res/h_puppi_met_res are still in the
# input files if the difference is ever wanted.
DISTRIBUTIONS = [
    ("jet_res", "h_jet_res",
     "(Jet p_{T} - GenJet p_{T}) / GenJet p_{T}", "Jet p_{T} resolution"),
    ("pf_met", "h_pf_met", "PF MET p_{T} [GeV]", "PF MET"),
    ("puppi_met", "h_puppi_met", "Puppi MET p_{T} [GeV]", "Puppi MET"),
]

# MET split along/across the dimuon q_T in Z->mumu events (section 7 of
# plot_jetmet_resolution.py), per MET type: "pf" -> h_pf_met_par etc.
MET_PREFIX = {"pf": "PF", "puppi": "Puppi"}
# TLatex gives a subscripted #perp no width, so whatever follows is drawn on
# top of it; the space inside the braces gives it one. #parallel is fine as is.
MET_COMP_LABEL = {"par": "MET_{#parallel}", "perp": "MET_{#perp }"}


def core_keys(met_type):
    """Page keys of the headline pages, in the order they open the PDF."""
    return ["jet_res", "resolution_etaAll", "pf_met", "puppi_met",
            f"{met_type}_met_par", f"{met_type}_met_perp",
            f"metsigma_{met_type}_par_qt", f"metsigma_{met_type}_perp_qt"]

# Page keys whose curve is a response, checked for agreement between variants.
RESPONSE_PREFIXES = ("response_", "metresponse_")


def open_file(path):
    f = ROOT.TFile.Open(path)
    if not f or f.IsZombie():
        print(f"ERROR: cannot open {path}")
        sys.exit(1)
    return f


def load_hist(rootfile, name, tag, required=True):
    """Read one histogram and detach it from the file, so it survives the
    TFile going out of scope. Returns None for a missing optional histogram —
    that is how output from an older version of plot_jetmet_resolution.py
    (three inclusive histograms only) still works here."""
    h = rootfile.Get(name)
    if not h:
        if required:
            print(f"ERROR: no histogram '{name}' in {rootfile.GetName()}")
            sys.exit(1)
        return None
    h = h.Clone(f"{name}_{tag}")
    h.SetDirectory(0)
    # Histograms from an older plot_jetmet_resolution.py were filled without
    # Sumw2, so they carry no stored errors and TH1::Divide falls back to a
    # nonsense error (~100% per bin). Enabling it here seeds sumw2 = content,
    # i.e. the sqrt(N) errors those unweighted fills should have. Current
    # output already has it, and Sumw2() on an existing structure is a no-op.
    if not h.GetSumw2N():
        h.Sumw2()
    return h


def discover_eta_tags(rootfile, prefix="h_jet_response_median_eta"):
    """Which |eta| slices the input was made with — read off the histogram
    names rather than re-declared here, so the two scripts cannot disagree
    about the binning."""
    tags = [k.GetName()[len(prefix):] for k in rootfile.GetListOfKeys()
            if k.GetName().startswith(prefix)]
    tags.sort(key=lambda t: (0, -1) if t == "All" else (1, int(t)))
    return tags


def filled_bins(h):
    return [h.GetBinContent(b) for b in range(1, h.GetNbinsX() + 1) if h.GetBinContent(b) != 0]


def draw_page(pdf, page, h_nom, timing_hists, labels, args):
    """Top pad: nominal + each timing variant overlaid.
    Bottom pad: ratio (timing / nominal) per bin, with a line at 1.0.

    Two kinds of page. 'count' pages are filled distributions: drawn as lines,
    optionally area-normalized, and their sparse ratio bins get suppressed.
    'profile' pages are the per-bin summary curves (a response or a resolution
    per pT/eta bin): drawn as points with error bars, never normalized, and
    every filled bin is meaningful so nothing is suppressed."""
    key, title, xtitle = page["key"], page["title"], page["xtitle"]
    is_count = page["kind"] == "count"

    c = ROOT.TCanvas(f"c_{key}", key, CANVAS_W, CANVAS_H)
    pad_top = ROOT.TPad(f"top_{key}", "", 0, 0.32, 1, 1)
    pad_bot = ROOT.TPad(f"bot_{key}", "", 0, 0.0, 1, 0.32)
    pad_top.SetLeftMargin(0.13)
    pad_top.SetBottomMargin(0.02)
    pad_bot.SetLeftMargin(0.13)
    pad_bot.SetTopMargin(0.03)
    pad_bot.SetBottomMargin(0.32)
    pad_top.SetLogy(args.logy and is_count)
    pad_top.SetLogx(page.get("logx", False))
    pad_bot.SetLogx(page.get("logx", False))
    pad_top.Draw()
    pad_bot.Draw()

    pad_top.cd()
    h_nom.SetLineColor(ROOT.kBlack)
    h_nom.SetMarkerColor(ROOT.kBlack)
    h_nom.SetMarkerStyle(20)
    h_nom.SetMarkerSize(0.8)
    h_nom.SetLineWidth(2)
    h_nom.SetTitle("")
    h_nom.GetXaxis().SetLabelSize(0)
    h_nom.GetXaxis().SetTitle("")
    if is_count:
        h_nom.GetYaxis().SetTitle("Normalized entries" if args.normalize else "Entries")
    h_nom.GetYaxis().SetTitleSize(0.05)
    h_nom.GetYaxis().SetTitleOffset(1.25)
    h_nom.GetYaxis().SetLabelSize(0.04)

    if is_count:
        ymax = max([h_nom.GetMaximum()] + [h.GetMaximum() for h in timing_hists])
        h_nom.SetMaximum(ymax * (30 if args.logy else 1.5))
        if not args.logy:
            h_nom.SetMinimum(0)
    else:
        # Empty (unfit) profile bins sit at exactly 0; range over filled bins
        # only, and keep the minimum above 0 so the empty ones fall off the pad
        # instead of drawing a row of points along the axis.
        vals = filled_bins(h_nom) + [v for h in timing_hists for v in filled_bins(h)]
        lo, hi = (min(vals), max(vals)) if vals else (0.0, 1.0)
        span = (hi - lo) or abs(hi) or 1.0
        h_nom.SetMinimum(max(lo - 0.3 * span, 1e-6))
        h_nom.SetMaximum(hi + 0.8 * span)

    draw_opt = "hist" if is_count else "E1"
    h_nom.Draw(draw_opt)
    for h, color in zip(timing_hists, COLORS):
        h.SetLineColor(color)
        h.SetMarkerColor(color)
        h.SetMarkerStyle(20)
        h.SetMarkerSize(0.8)
        h.SetLineWidth(2)
        h.Draw(draw_opt + " same")

    # Pushed right so it clears the subtitle block on the left.
    leg = ROOT.TLegend(0.55, 0.64, 0.92, 0.88)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.030)
    if is_count:
        leg.AddEntry(h_nom, f"nominal PF  #mu={h_nom.GetMean():.3f}, RMS={h_nom.GetRMS():.3f}", "l")
        for h, lbl in zip(timing_hists, labels):
            leg.AddEntry(h, f"timing PF ({lbl})  #mu={h.GetMean():.3f}, RMS={h.GetRMS():.3f}", "l")
    else:
        leg.AddEntry(h_nom, "nominal PF", "lp")
        for h, lbl in zip(timing_hists, labels):
            leg.AddEntry(h, f"timing PF ({lbl})", "lp")
    leg.Draw()

    cms = ROOT.TLatex()
    cms.SetNDC()
    cms.SetTextSize(0.05)
    cms.DrawLatex(0.13, 0.94, "#bf{CMS} #it{Simulation}")
    hdr = ROOT.TLatex()
    hdr.SetNDC()
    hdr.SetTextSize(0.040)
    hdr.DrawLatex(0.42, 0.94, title)

    # Spell out what the y axis is on the page itself — "sigma/median" alone
    # does not say which sigma, of what, over what.
    sub = ROOT.TLatex()
    sub.SetNDC()
    sub.SetTextSize(0.033)
    for k, line in enumerate(page.get("subtitle", [])):
        sub.DrawLatex(0.18, 0.86 - 0.052 * k, line)

    hline = page.get("hline")
    top_line = None
    if hline is not None:
        xax = h_nom.GetXaxis()
        top_line = ROOT.TLine(xax.GetXmin(), hline, xax.GetXmax(), hline)
        top_line.SetLineStyle(2)
        top_line.SetLineColor(ROOT.kGray + 2)
        top_line.Draw()

    pad_bot.cd()
    rmin, rmax = page.get("ratio_range", (args.ratio_min, args.ratio_max))
    ratios = []
    for i, (h, color) in enumerate(zip(timing_hists, COLORS)):
        r = h.Clone(f"ratio_{key}_{i}")
        r.SetDirectory(0)
        r.Divide(h_nom)
        if is_count:
            # Blank bins where the nominal is too sparse to say anything: their
            # ratio errors are ~100% and the tall bars swamp the bulk of the
            # distribution, which is where the real difference lives. Raw counts
            # are recovered as (content/error)^2 so this works after --normalize.
            for b in range(1, r.GetNbinsX() + 1):
                err = h_nom.GetBinError(b)
                raw = (h_nom.GetBinContent(b) / err) ** 2 if err > 0 else 0.0
                if raw < args.ratio_min_entries:
                    r.SetBinContent(b, 0.0)
                    r.SetBinError(b, 0.0)
        r.SetTitle("")
        r.SetLineColor(color)
        r.SetMarkerColor(color)
        r.SetMarkerStyle(20)
        r.SetMarkerSize(0.7)
        r.GetYaxis().SetTitle("timing / nominal")
        r.GetYaxis().SetTitleSize(0.11)
        r.GetYaxis().SetTitleOffset(0.42)
        r.GetYaxis().SetLabelSize(0.09)
        r.GetYaxis().SetNdivisions(505)
        r.GetXaxis().SetTitle(xtitle)
        r.GetXaxis().SetTitleSize(0.12)
        r.GetXaxis().SetLabelSize(0.10)
        if page.get("logx", False):
            r.GetXaxis().SetMoreLogLabels()   # else 20-400 GeV shows only "10^{2}"
            r.GetXaxis().SetNoExponent()
        r.SetMinimum(rmin)
        r.SetMaximum(rmax)
        r.Draw("E1" if i == 0 else "E1 same")
        ratios.append(r)

    xmin = h_nom.GetXaxis().GetXmin()
    xmax = h_nom.GetXaxis().GetXmax()
    line = ROOT.TLine(xmin, 1.0, xmax, 1.0)
    line.SetLineStyle(2)
    line.SetLineColor(ROOT.kGray + 2)
    line.Draw()

    c.Print(pdf)
    return c, pad_top, pad_bot, ratios, leg, line, cms, hdr, top_line, sub  # keep alive


def draw_divider(pdf):
    """Title page separating the headline pages from the cross-checks."""
    c = ROOT.TCanvas("c_backup", "", CANVAS_W, CANVAS_H)
    t = ROOT.TLatex()
    t.SetNDC()
    t.SetTextAlign(22)
    t.SetTextSize(0.07)
    t.DrawLatex(0.5, 0.55, "Backup")
    t.SetTextSize(0.035)
    t.DrawLatex(0.5, 0.45, "cross-checks behind the headline pages")
    c.Print(pdf)


def build_pages(f_nom, args):
    """Assemble the page list from what the nominal file actually contains.
    Returns (headline pages in core_keys order, backup pages)."""
    pages = []
    for key, hname, xtitle, title in DISTRIBUTIONS:
        if not f_nom.Get(hname):
            continue
        pages.append(dict(key=key, hist=hname, xtitle=xtitle, title=title, kind="count"))

    res_name = f"h_jet_resolution_{args.resolution_estimator}"
    available = discover_eta_tags(f_nom)
    # The eta-inclusive slice is always made: its resolution is a headline page.
    wanted = available if "all" in args.eta_slices else [t for t in available
                                                          if t in args.eta_slices or t == "All"]
    for tag in wanted:
        # The eta-slice label is the histogram title written by the producer,
        # so the pages stay labelled correctly under a custom --eta-bins.
        label = f_nom.Get(f"h_jet_response_median_eta{tag}").GetTitle()
        pages.append(dict(key=f"response_eta{tag}", hist=f"h_jet_response_median_eta{tag}",
                          xtitle="GenJet p_{T} [GeV]", title=f"Median response, {label}",
                          kind="profile", logx=True, hline=1.0,
                          ratio_range=args.response_ratio_range,
                          subtitle=["median of R = p_{T}^{reco} / p_{T}^{gen}"]))
        pages.append(dict(key=f"resolution_eta{tag}", hist=f"{res_name}_eta{tag}",
                          xtitle="GenJet p_{T} [GeV]",
                          title=f"Jet p_{{T}} resolution, {label}",
                          kind="profile", logx=True,
                          ratio_range=args.resolution_ratio_range,
                          subtitle=["R = p_{T}^{reco} / p_{T}^{gen} per bin",
                                    "#sigma_{R}: " + ("truncated Gaussian fit of R"
                                                       if args.resolution_estimator == "fit"
                                                       else "(q_{84} - q_{16})/2 of R"),
                                    "plotted: #sigma_{R} / median(R)"]))

    # MET along / across the Z. Each page is only added when the nominal file
    # has its histogram, so files written before the decomposition existed
    # give exactly the pages above.
    z_text = "Z#rightarrow#mu#mu events"
    for t in args.met_types:
        prefix = MET_PREFIX[t]
        candidates = []
        for comp in ("par", "perp"):
            candidates.append(dict(key=f"{t}_met_{comp}", hist=f"h_{t}_met_{comp}",
                                   xtitle=f"{prefix} {MET_COMP_LABEL[comp]} [GeV]",
                                   title=f"{prefix} {MET_COMP_LABEL[comp]}", kind="count"))
        candidates.append(dict(key=f"metresponse_{t}_qt", hist=f"h_{t}_recoil_response_qt",
                               xtitle="q_{T}^{#mu#mu} [GeV]",
                               title=f"{prefix} MET recoil response", kind="profile", hline=1.0,
                               ratio_range=args.response_ratio_range,
                               subtitle=[z_text, "R = 1 + median(MET_{#parallel}) / <q_{T}>"]))
        for comp, axis, xtitle in (("par", "qt", "q_{T}^{#mu#mu} [GeV]"),
                                   ("perp", "qt", "q_{T}^{#mu#mu} [GeV]"),
                                   ("perp", "npv", "Good primary vertices")):
            candidates.append(dict(key=f"metsigma_{t}_{comp}_{axis}",
                                   hist=f"h_{t}_sigma_{comp}_{axis}",
                                   xtitle=xtitle,
                                   title=f"{prefix} {MET_COMP_LABEL[comp]} resolution",
                                   kind="profile", ratio_range=args.resolution_ratio_range,
                                   subtitle=[z_text, "#sigma = (q_{84} - q_{16})/2 of "
                                             + MET_COMP_LABEL[comp]]))
        pages += [p for p in candidates if f_nom.Get(p["hist"])]

    core = core_keys(args.met_types[0])
    by_key = {p["key"]: p for p in pages}
    headline = [by_key[k] for k in core if k in by_key]
    backup = [p for p in pages if p["key"] not in core]
    return headline, backup


def check_response_agreement(hists, labels, tolerance):
    """The relative resolution divides by each variant's own median response, so
    it only compares like with like if the responses themselves agree. Flag any
    bin where they don't — there the resolution ratio is partly a response
    shift, not a genuine resolution change. Covers the jet response and the
    MET recoil response alike."""
    offenders = []
    for key, (h_nom, h_timing) in hists.items():
        if not key.startswith(RESPONSE_PREFIXES):
            continue
        for h, lbl in zip(h_timing, labels):
            for b in range(1, h_nom.GetNbinsX() + 1):
                nom, tim = h_nom.GetBinContent(b), h.GetBinContent(b)
                if nom == 0 or tim == 0:
                    continue
                dev = tim / nom - 1.0
                if abs(dev) > tolerance:
                    offenders.append((key, lbl, h_nom.GetBinLowEdge(b),
                                      h_nom.GetBinLowEdge(b + 1), nom, tim, dev))
    return offenders


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                      formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--nominal", default="resolution_nominal.root",
                         help="Histogram file for nominal PF (from plot_jetmet_resolution.py)")
    parser.add_argument("--timing", nargs="+", default=["resolution_timing3ns.root"],
                         help="Histogram file(s) for timing PF, one per threshold")
    parser.add_argument("--labels", nargs="+", default=["3ns"],
                         help="Label per --timing file, e.g. 1ns 3ns 5ns")
    parser.add_argument("--output", default="resolution_nominal_vs_timing.pdf", help="Output PDF")
    parser.add_argument("--rootfile", default="resolution_nominal_vs_timing.root",
                         help="Output ROOT file with the overlaid histograms and ratios")
    parser.add_argument("--eta-slices", nargs="+", default=["All"],
                         help="Which |eta| slices get response/resolution pages in the backup: "
                              "'all' for every slice in the input, or slice indices like 0 1 2. "
                              "The eta-inclusive slice is always included")
    parser.add_argument("--resolution-estimator", choices=["fit", "quantile"], default="fit",
                         help="Which per-bin width to overlay: the truncated Gaussian fit sigma or "
                              "the quantile-based sigma_eff. Both are in the input files")
    parser.add_argument("--normalize", action="store_true",
                         help="Scale the distribution histograms to unit area before overlaying. "
                              "Use when the variants were run over different numbers of events — "
                              "otherwise the ratio panel measures statistics, not the PF change. "
                              "Never applied to the response/resolution profiles")
    parser.add_argument("--logy", action="store_true",
                         help="Log scale on the distribution overlay pads")
    parser.add_argument("--ratio-min", type=float, default=0.5,
                         help="Ratio panel y-axis minimum, distribution pages")
    parser.add_argument("--ratio-max", type=float, default=1.5,
                         help="Ratio panel y-axis maximum, distribution pages")
    parser.add_argument("--response-ratio-range", type=float, nargs=2, default=(0.95, 1.05),
                         metavar=("MIN", "MAX"), help="Ratio panel range, response pages")
    parser.add_argument("--resolution-ratio-range", type=float, nargs=2, default=(0.8, 1.2),
                         metavar=("MIN", "MAX"), help="Ratio panel range, resolution pages")
    parser.add_argument("--ratio-min-entries", type=float, default=10.0,
                         help="Skip ratio points where the nominal bin has fewer raw entries "
                              "than this (their errors are ~100%% and hide the bulk). "
                              "Distribution pages only")
    parser.add_argument("--response-tolerance", type=float, default=0.01,
                         help="Flag bins where the timing/nominal median response differs by more "
                              "than this fraction — there the resolution/median comparison is "
                              "mixing a response shift into the resolution")
    parser.add_argument("--met-types", nargs="+", choices=["pf", "puppi"], default=["pf"],
                         help="Which MET gets the MET_par/MET_perp pages (six per type). The first "
                              "one fills the headline pages, the rest go to the backup. PF by "
                              "default: it sits one layer closer to the PF clustering change than "
                              "Puppi, whose own PU reweighting can partly mask it")
    parser.add_argument("--core-only", action="store_true",
                         help="Write only the eight headline pages, no backup section")
    args = parser.parse_args()

    if len(args.timing) != len(args.labels):
        print("ERROR: --timing and --labels must have the same length")
        sys.exit(1)

    f_nom = open_file(args.nominal)
    files_timing = [open_file(p) for p in args.timing]

    headline, backup = build_pages(f_nom, args)
    if args.core_only:
        backup = []
    pages = headline + backup

    # Load everything up front so the summary tables can be printed before any
    # drawing, and so normalization is applied consistently across variants.
    hists = {}  # page key -> (h_nominal, [h_timing...])
    for page in pages:
        h_nom = load_hist(f_nom, page["hist"], "nominal")
        h_timing = [load_hist(f, page["hist"], f"timing_{lbl}")
                    for f, lbl in zip(files_timing, args.labels)]
        if args.normalize and page["kind"] == "count":
            for h in [h_nom] + h_timing:
                if h.Integral() > 0:
                    h.Scale(1.0 / h.Integral())
        hists[page["key"]] = (h_nom, h_timing)

    print(f"{'observable':<16} {'variant':<16} {'entries':>10} {'mean':>10} {'RMS':>10} "
          f"{'RMS/nominal':>12}")
    for page in pages:
        if page["kind"] != "count":
            continue
        h_nom, h_timing = hists[page["key"]]
        print(f"{page['key']:<16} {'nominal':<16} {h_nom.GetEntries():>10.0f} "
              f"{h_nom.GetMean():>10.4f} {h_nom.GetRMS():>10.4f} {1.0:>12.4f}")
        for h, lbl in zip(h_timing, args.labels):
            frac = h.GetRMS() / h_nom.GetRMS() if h_nom.GetRMS() > 0 else float("nan")
            print(f"{'':<16} {'timing ' + lbl:<16} {h.GetEntries():>10.0f} "
                  f"{h.GetMean():>10.4f} {h.GetRMS():>10.4f} {frac:>12.4f}")

    # Per-bin resolution table — the point of the whole study, so it goes to
    # the terminal as numbers rather than only into the ratio panel.
    res_pages = [p for p in pages if p["key"].startswith("resolution_")]
    if res_pages:
        print(f"\nRelative resolution ({args.resolution_estimator} width / median response), "
              f"timing / nominal per bin")
    for page in res_pages:
        h_nom, h_timing = hists[page["key"]]
        print(f"\n  {page['title']}")
        header = f"    {'bin':<16} {'nominal':>10}"
        for lbl in args.labels:
            header += f" {lbl:>10} {'ratio':>8}"
        print(header)
        for b in range(1, h_nom.GetNbinsX() + 1):
            nom = h_nom.GetBinContent(b)
            if nom == 0:
                continue
            # The producer's top pT edge is above anything in the sample, so the
            # last bin is open-ended in practice — label it that way.
            edges = (f">{h_nom.GetBinLowEdge(b):g}" if b == h_nom.GetNbinsX()
                     else f"{h_nom.GetBinLowEdge(b):g}-{h_nom.GetBinLowEdge(b + 1):g}")
            row = f"    {edges:<16} {nom:>10.4f}"
            for h in h_timing:
                tim = h.GetBinContent(b)
                row += f" {tim:>10.4f} {tim / nom if tim else float('nan'):>8.4f}"
            print(row)

    offenders = check_response_agreement(hists, args.labels, args.response_tolerance)
    if offenders:
        print(f"\nWARNING: median response differs by more than "
              f"{100 * args.response_tolerance:g}% in {len(offenders)} bin(s). The relative "
              f"resolution divides by each variant's own median, so in these bins the resolution "
              f"ratio also reflects the response shift:")
        for key, lbl, lo, hi, nom, tim, dev in offenders:
            print(f"    {key:<24} {lbl:<8} bin {lo:g}-{hi:g}: "
                  f"nominal {nom:.4f}, timing {tim:.4f} ({100 * dev:+.2f}%)")
    elif any(k.startswith(RESPONSE_PREFIXES) for k in hists):
        print(f"\nMedian response agrees between variants to within "
              f"{100 * args.response_tolerance:g}% in every bin — the resolution/median "
              f"comparison below is like-for-like.")

    met_pages = [p for p in pages if p["key"].startswith(("metresponse_", "metsigma_"))]
    if met_pages:
        print("\nMET along/across q_T (Z->mumu), timing / nominal per bin "
              "(R = 1 + median(MET_par)/<q_T>; widths (q84-q16)/2 in GeV)")
    for page in met_pages:
        h_nom, h_timing = hists[page["key"]]
        print(f"\n  {page['key']}")
        header = f"    {'bin':<16} {'nominal':>10}"
        for lbl in args.labels:
            header += f" {lbl:>10} {'ratio':>8}"
        print(header)
        for b in range(1, h_nom.GetNbinsX() + 1):
            nom = h_nom.GetBinContent(b)
            if nom == 0:
                continue
            row = f"    {h_nom.GetBinLowEdge(b):g}-{h_nom.GetBinLowEdge(b + 1):<10g} {nom:>10.4f}"
            for h in h_timing:
                tim = h.GetBinContent(b)
                row += f" {tim:>10.4f} {tim / nom if tim else float('nan'):>8.4f}"
            print(row)

    pdf = args.output
    ROOT.TCanvas("c_open", "", CANVAS_W, CANVAS_H).Print(pdf + "[")

    kept = []
    for page in pages:
        if backup and page is backup[0]:
            draw_divider(pdf)
        h_nom, h_timing = hists[page["key"]]
        kept.append(draw_page(pdf, page, h_nom, h_timing, args.labels, args))

    ROOT.TCanvas("c_close", "", CANVAS_W, CANVAS_H).Print(pdf + "]")

    out = ROOT.TFile(args.rootfile, "RECREATE")
    for page in pages:
        h_nom, h_timing = hists[page["key"]]
        h_nom.Write()
        for h in h_timing:
            h.Write()
    for entry in kept:
        for r in entry[3]:
            r.Write()
    out.Close()

    print(f"\nPlots saved to {pdf}")
    print(f"Histograms saved to {args.rootfile}")


if __name__ == "__main__":
    main()
