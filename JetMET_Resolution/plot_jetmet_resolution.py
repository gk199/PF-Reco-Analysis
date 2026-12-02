#!/usr/bin/env python3
"""
Jet and MET resolution (reco vs. gen) from ZJetsPU NanoAOD.

Runs on one PF variant; run it once per variant and overlay the outputs with
compare_jetmet_resolution.py (same pattern as Plotting/compare_qcd_ratio.py).

Seven pages, deliberately few — the point is to understand these before adding
more:
  1-3. the three original inclusive distributions — jet (reco-gen)/gen,
       PF MET reco-gen, Puppi MET reco-gen
  4.   inclusive jet response R = pT_reco/pT_gen, with the truncated Gaussian
       fit drawn on top
  5.   R in GenJet pT bins, eta-inclusive, area-normalized
  6.   median R vs. GenJet pT, one curve per |eta| slice
  7.   resolution sigma(R)/median(R) vs. GenJet pT, one curve per |eta| slice

Then six MET pages from the Z->mumu events, with MET split along and across
the dimuon transverse momentum q_T (the reconstructed Z pT, which the hadronic
recoil has to balance), PF and Puppi overlaid on each:
  8-9.   MET_par (along q_T: hadronic recoil scale and resolution) and
         MET_perp (across q_T: pileup / underlying-event noise)
  10.    recoil response R = 1 + median(MET_par)/<q_T> vs. q_T
  11-12. width of MET_par and of MET_perp vs. q_T
  13.    width of MET_perp vs. the number of good primary vertices

The per-bin width comes from a truncated (iterative +-N sigma) Gaussian fit of
the response core; a median/quantile width is computed alongside and written
out (--resolution-estimator switches which one is drawn), since both avoid
mean/RMS, which the non-Gaussian low-response tail biases badly here.

On dividing the width by the median response: JECs *are* applied here —
    NanoAOD's Jet_pt is the corrected pT (Jet_rawFactor is nonzero for 100% of
    jets, ~21% average correction), and --raw-jets switches to the raw pT. What
    has not been redone is the PF calibration itself, which is not re-derived
    after the clusterizer is modified for timing PF; the JEC payload is also
    the central one, derived for standard PF on central MC rather than this
    private high-PU sample. The upshot is a median response ~1.19, not 1, so an
    absolute width is not comparable across pT bins and dividing by the median
    is the right normalization. That only makes the *variants* comparable if
    their responses agree — compare_jetmet_resolution.py checks and warns.

Usage:
  python3 plot_jetmet_resolution.py \
      --input "/eos/user/g/gkopp/PF_ZJetsPU/nano_timing3ns/*.root" \
      --output resolution_timing3ns.root \
      --pdf resolution_timing3ns.pdf
"""

import argparse
import glob
from array import array

import uproot
import awkward as ak
import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

COLORS = [ROOT.kBlack, ROOT.kRed + 1, ROOT.kBlue + 1, ROOT.kGreen + 2,
          ROOT.kMagenta + 1, ROOT.kOrange + 1, ROOT.kCyan + 2, ROOT.kYellow + 3]

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--input", default="/eos/user/g/gkopp/PF_ZJetsPU/nano_timing3ns/*.root",
                     help="Glob pattern for input NanoAOD files")
parser.add_argument("--output", default="resolution_timing3ns.root", help="Output ROOT file with histograms")
parser.add_argument("--pdf", default="resolution_timing3ns.pdf", help="Output PDF")
parser.add_argument("--raw-jets", action="store_true",
                     help="Use the uncorrected jet pT, Jet_pt*(1-Jet_rawFactor), instead of the "
                          "JEC-corrected Jet_pt. Worth looking at: on this sample the raw median "
                          "response is ~1.02 while the corrected one is ~1.19, i.e. the central "
                          "JEC payload over-corrects here")
parser.add_argument("--min-genjet-pt", type=float, default=20.0,
                     help="GenJet pT threshold [GeV] — below this, jets are mostly noise/soft "
                          "radiation rather than genuine resolution effects")
parser.add_argument("--no-lepton-cleaning", action="store_true",
                     help="Keep gen jets that overlap a dressed gen lepton. Off by default: AK4 "
                          "gen jets include the Z->ee/mumu decay leptons, and in this sample ~57%% "
                          "of gen jets above 20 GeV are one (visible as a Jacobian peak at "
                          "M_Z/2 in the GenJet spectrum). Those 'jets' are ECAL/tracker objects "
                          "and dilute any HCAL-clustering effect")
parser.add_argument("--lepton-cleaning-dr", type=float, default=0.4,
                     help="Drop gen jets within this dR of a dressed gen lepton")
parser.add_argument("--pt-bins", default="20,30,40,60,400",
                     help="GenJet pT bin edges [GeV], comma-separated. The last bin is open-ended "
                          "in practice (nothing in this sample reaches 400 GeV) and is labelled "
                          "as such; above ~60 GeV there are too few hadronic jets here to split "
                          "further")
parser.add_argument("--eta-bins", default="0,1.3,2.5,3.0,5.0",
                     help="|GenJet eta| bin edges, comma-separated. Default splits HB / HE / "
                          "HE-HF transition / HF, since the timing cut acts on HCAL clusters")
parser.add_argument("--min-bin-entries", type=int, default=50,
                     help="Bins with fewer jets than this are left empty rather than fit")
parser.add_argument("--fit-nsigma", type=float, default=1.5,
                     help="Truncated Gaussian fit range, in units of the current sigma estimate. "
                          "The fit is iterated so the range tracks the fitted core")
parser.add_argument("--fit-iterations", type=int, default=3, help="Truncated-fit iterations")
parser.add_argument("--resolution-estimator", choices=["fit", "quantile"], default="fit",
                     help="Which estimator to draw on the summary pages. Both are always written "
                          "to the output ROOT file")
parser.add_argument("--qt-bins", default="0,10,20,30,50,75,100,150,300",
                     help="Dimuon q_T bin edges [GeV] for the MET_par/MET_perp pages. The median "
                          "q_T in this sample is ~13 GeV, so the low bins carry most events")
parser.add_argument("--npv-bins", default="0,25,35,45,55,65,100",
                     help="PV_npvsGood bin edges for the MET_perp-vs-pileup page (this sample "
                          "spans ~32-67)")
args = parser.parse_args()

PT_LABEL = "p_{T}^{raw}" if args.raw_jets else "p_{T}^{reco}"
PT_EDGES = [float(x) for x in args.pt_bins.split(",")]
ETA_EDGES = [float(x) for x in args.eta_bins.split(",")]
QT_EDGES = [float(x) for x in args.qt_bins.split(",")]
NPV_EDGES = [float(x) for x in args.npv_bins.split(",")]

# Response histogram binning, shared by every R = pT_reco/pT_gen histogram.
# 0.05-wide bins: fine enough for the truncated fit to have ~10 bins across the
# core, coarse enough that a single (pT, eta) cell is not mostly empty bins.
RESP_NBINS, RESP_MIN, RESP_MAX = 50, 0.0, 2.5
RESP_TITLE = f";Jet {PT_LABEL} / p_{{T}}^{{gen}};Jets"

# Reco MET, 4 GeV bins. This is what the variants are compared on: GenMET is
# ~0 in this sample (Z->ee/mumu has no prompt neutrinos — measured mean 0.29 GeV,
# 91% of events below 1 GeV, no taus among the dressed leptons), so subtracting
# it only shifted the distribution by well under a GeV while making the axis
# harder to read.
RECO_MET_NBINS, RECO_MET_MIN, RECO_MET_MAX = 50, 0.0, 200.0

# MET (reco - gen), kept for continuity: still written to the output file, no
# longer drawn or overlaid. Asymmetric about zero because the distribution is —
# this sample's MET sits ~40 GeV above GenMET (see the JEC / high-PU discussion
# in ZJets_PU_Resolution_Study_TODO.md step 6), so the old symmetric -100..100
# window had nothing below -20 and spilled 1108 events into the overflow.
MET_NBINS, MET_MIN, MET_MAX = 50, -20.0, 180.0
MET_TITLE = ";Reco MET p_{T} - GenMET p_{T} [GeV];Events"

# Spelled out on the resolution page itself — "sigma/median" means little on
# its own, and which sigma it is matters.
RESOLUTION_SUBTITLE = [
    f"R = {PT_LABEL} / p_{{T}}^{{gen}}, per (p_{{T}}^{{gen}}, |#eta^{{gen}}|) bin",
    ("#sigma_{R}: truncated Gaussian fit of R" if args.resolution_estimator == "fit"
     else "#sigma_{R} = (q_{84} - q_{16})/2 of R"),
    "plotted: #sigma_{R} / median(R)",
]


def pt_bin_label(i):
    lo, hi = PT_EDGES[i], PT_EDGES[i + 1]
    if i == len(PT_EDGES) - 2:
        return f"p_{{T}}^{{gen}} > {lo:g} GeV"
    return f"{lo:g} #leq p_{{T}}^{{gen}} < {hi:g} GeV"

# ─────────────────────────────────────────────────────────────────────────
# 1. Find input files and read the branches we need.
#    uproot + awkward handle NanoAOD's jagged arrays (variable N jets per
#    event) far more naturally than a PyROOT TTree GetEntry loop — same
#    tool EventDisplay/PF_HCAL_rechit_cluster.py already uses in this repo.
#    PyROOT is used below only for histogramming/fitting/plotting, matching
#    the convention in Plotting/*.py.
# ─────────────────────────────────────────────────────────────────────────
files = sorted(glob.glob(args.input))
if not files:
    raise RuntimeError(f"No files matched: {args.input}")
print(f"Found {len(files)} input file(s)")

branches = [
    "Jet_pt", "Jet_eta", "Jet_rawFactor", "Jet_genJetIdx", "GenJet_pt", "GenJet_eta", "GenJet_phi",
    "GenDressedLepton_pt", "GenDressedLepton_eta", "GenDressedLepton_phi",
    "PFMET_pt", "PFMET_phi", "PuppiMET_pt", "PuppiMET_phi", "GenMET_pt", "GenMET_phi",
    # for the MET_par / MET_perp pages (section 7)
    "Muon_pt", "Muon_eta", "Muon_phi", "Muon_charge", "Muon_tightId", "Muon_pfRelIso04_all",
    "PV_npvsGood",
]
events = uproot.concatenate([f + ":Events" for f in files], filter_name=branches)
print(f"Loaded {len(events)} events")

# ─────────────────────────────────────────────────────────────────────────
# 2. Gen-matched jets. Jet_genJetIdx is NanoAOD's own gen-matching (>= 0
#    means matched to GenJet at that index; -1 means unmatched) — no manual
#    ΔR matching needed. The GenJet_pt threshold is applied to the gen jet,
#    not the reco jet, since we bin by the "truth" the reconstruction is
#    being compared against (cutting on reco pT would sculpt the response).
# ─────────────────────────────────────────────────────────────────────────
def genjet_lepton_dr(ev):
    """ΔR from each gen jet to the nearest dressed gen lepton (99 if the event
    has none). Gen-level on purpose: the same jets are then dropped in every PF
    variant, whereas a reco-level lepton veto could itself differ between them
    and fake a resolution difference."""
    pe = ak.cartesian({"j": ev["GenJet_eta"], "l": ev["GenDressedLepton_eta"]}, nested=True)
    pp = ak.cartesian({"j": ev["GenJet_phi"], "l": ev["GenDressedLepton_phi"]}, nested=True)
    deta = pe["j"] - pe["l"]
    dphi = (pp["j"] - pp["l"] + np.pi) % (2 * np.pi) - np.pi
    return ak.fill_none(ak.min(np.sqrt(deta ** 2 + dphi ** 2), axis=-1), 99.0)


has_match = events["Jet_genJetIdx"] >= 0
gen_idx = events["Jet_genJetIdx"][has_match]
matched_genjet_pt = events["GenJet_pt"][gen_idx]
matched_genjet_eta = events["GenJet_eta"][gen_idx]
matched_lepton_dr = genjet_lepton_dr(events)[gen_idx]
# Jet_pt is JEC-corrected; the raw pT is recovered as Jet_pt*(1-Jet_rawFactor).
jet_pt = events["Jet_pt"] * (1.0 - events["Jet_rawFactor"]) if args.raw_jets else events["Jet_pt"]
matched_jet_pt = jet_pt[has_match]

sel = matched_genjet_pt > args.min_genjet_pt
n_before = int(ak.sum(sel))
if not args.no_lepton_cleaning:
    sel = sel & (matched_lepton_dr > args.lepton_cleaning_dr)

gen_pt = ak.to_numpy(ak.flatten(matched_genjet_pt[sel]))
gen_abseta = np.abs(ak.to_numpy(ak.flatten(matched_genjet_eta[sel])))
reco_pt = ak.to_numpy(ak.flatten(matched_jet_pt[sel]))

response = reco_pt / gen_pt              # R = pT_reco / pT_gen
jet_resolution = response - 1.0          # (reco - gen) / gen, the original variable
if args.no_lepton_cleaning:
    print(f"Jet resolution: {len(jet_resolution)} gen-matched jets above {args.min_genjet_pt} GeV "
          f"(no lepton cleaning)")
else:
    print(f"Jet resolution: {len(jet_resolution)} gen-matched jets above {args.min_genjet_pt} GeV "
          f"after lepton cleaning — dropped {n_before - len(jet_resolution)} of {n_before} "
          f"({100.0 * (n_before - len(jet_resolution)) / max(n_before, 1):.1f}%) within "
          f"dR < {args.lepton_cleaning_dr:g} of a dressed gen lepton")

# ─────────────────────────────────────────────────────────────────────────
# 3. MET resolution: reco - gen (absolute difference, not relative —
#    GenMET can be close to zero in low-activity events, which would blow
#    up a relative resolution). Both PF and Puppi MET, not the bare
#    "MET_pt" alias (doesn't exist in this private production — see
#    ZJets_PU_Resolution_Study_TODO.md step 4). Tracking both rather than
#    picking one: PF MET sits one layer closer to the seed-timing PF
#    clustering change this whole study varies, Puppi MET is what real
#    analyses actually use (its own per-particle PU reweighting may
#    partially mask the timing-PF effect, which is itself an interesting
#    comparison). The parallel/perpendicular decomposition relative to the
#    Z direction, the more standard MET resolution metric, is section 7.
# ─────────────────────────────────────────────────────────────────────────
pf_met_resolution = ak.to_numpy(events["PFMET_pt"] - events["GenMET_pt"])
puppi_met_resolution = ak.to_numpy(events["PuppiMET_pt"] - events["GenMET_pt"])
print(f"MET resolution: {len(pf_met_resolution)} events")


# ─────────────────────────────────────────────────────────────────────────
# 4. Helpers: histogram filling, the truncated Gaussian fit, and the
#    quantile-based summary.
# ─────────────────────────────────────────────────────────────────────────
def new_hist(name, title, nbins, xlo, xhi):
    h = ROOT.TH1F(name, title, nbins, xlo, xhi)
    h.Sumw2()   # so bin errors are stored; without it TH1::Divide downstream
    return h    # falls back to a nonsense ~100% per-bin error


def new_profile(name, title, edges):
    h = ROOT.TH1F(name, title, len(edges) - 1, array("d", edges))
    h.Sumw2()
    return h


def fill(h, values):
    if len(values):
        v = np.ascontiguousarray(values, dtype=np.float64)
        h.FillN(len(v), v, np.ones(len(v)))


def fit_truncated_gaussian(h, n_sigma, n_iter):
    """Iterative Gaussian fit restricted to +-n_sigma around the running fit,
    so the result tracks the response *core* and ignores the long low-response
    tail (mis-matched / out-of-cone jets) that would drag a plain RMS. Returns
    the fitted TF1, attached to the histogram on the final pass so it is drawn
    and written out, or None if the fit never converged."""
    if h.GetEntries() < 2 or h.GetRMS() <= 0:
        return None
    mu, sigma = h.GetMean(), h.GetRMS()
    f = None
    for it in range(n_iter):
        f = ROOT.TF1(f"fit_{h.GetName()}", "gaus", mu - n_sigma * sigma, mu + n_sigma * sigma)
        f.SetParameters(h.GetMaximum(), mu, sigma)
        # "N" on all but the last pass: intermediate fits are scaffolding, only
        # the converged one should end up attached to the histogram.
        res = h.Fit(f, "QRS" + ("" if it == n_iter - 1 else "N"))
        if not res.Get() or not res.IsValid():
            return None
        mu, sigma = f.GetParameter(1), f.GetParameter(2)
        if sigma <= 0:
            return None
    return f


def summarize(values, hist, fit=True):
    """Per-bin response/width, both ways. Quantile estimates come from the
    unbinned array (no binning bias); the fit necessarily uses the histogram.
    fit=False gives the quantile estimates only (used for MET, section 7)."""
    n = len(values)
    out = {"n": n}
    if n < args.min_bin_entries:
        return out

    q16, q50, q84 = np.percentile(values, [15.865, 50.0, 84.135])
    sigma_eff = 0.5 * (q84 - q16)
    out["median"] = q50
    out["median_err"] = 1.2533 * sigma_eff / np.sqrt(n)   # Gaussian median s.e.
    out["sigma_eff"] = sigma_eff
    out["sigma_eff_err"] = sigma_eff / np.sqrt(2.0 * n)

    f = fit_truncated_gaussian(hist, args.fit_nsigma, args.fit_iterations) if fit else None
    if f is not None:
        out["fit"] = f
        out["mu"] = f.GetParameter(1)
        out["mu_err"] = f.GetParError(1)
        out["sigma"] = f.GetParameter(2)
        out["sigma_err"] = f.GetParError(2)
    return out


def set_point(h, ibin, value, error):
    h.SetBinContent(ibin, value)
    h.SetBinError(ibin, error)


def ratio_err(num, num_err, den, den_err):
    """Error on num/den, treating the two as uncorrelated. They are not (both
    come from the same jets), so this is a conservative over-estimate — fine
    for a visual error bar, not for a precision uncertainty."""
    if num == 0 or den == 0:
        return 0.0
    return abs(num / den) * np.sqrt((num_err / num) ** 2 + (den_err / den) ** 2)


# ─────────────────────────────────────────────────────────────────────────
# 5. Inclusive histograms.
# ─────────────────────────────────────────────────────────────────────────
h_jet_res = new_hist("h_jet_res", ";(Jet p_{T} - GenJet p_{T}) / GenJet p_{T};Jets", 60, -1.5, 1.5)
fill(h_jet_res, jet_resolution)

# Reco MET itself — the MET quantity the variants are compared on.
h_pf_met = new_hist("h_pf_met", ";PF MET p_{T} [GeV];Events",
                    RECO_MET_NBINS, RECO_MET_MIN, RECO_MET_MAX)
fill(h_pf_met, ak.to_numpy(events["PFMET_pt"]))

h_puppi_met = new_hist("h_puppi_met", ";Puppi MET p_{T} [GeV];Events",
                       RECO_MET_NBINS, RECO_MET_MIN, RECO_MET_MAX)
fill(h_puppi_met, ak.to_numpy(events["PuppiMET_pt"]))

# GenMET, on a range that suits its actual size — this is the evidence for
# comparing reco MET directly rather than reco - gen.
h_gen_met = new_hist("h_gen_met", ";GenMET p_{T} [GeV];Events", 40, 0.0, 20.0)
fill(h_gen_met, ak.to_numpy(events["GenMET_pt"]))

h_pf_met_res = new_hist("h_pf_met_res", MET_TITLE, MET_NBINS, MET_MIN, MET_MAX)
fill(h_pf_met_res, pf_met_resolution)

h_puppi_met_res = new_hist("h_puppi_met_res", MET_TITLE, MET_NBINS, MET_MIN, MET_MAX)
fill(h_puppi_met_res, puppi_met_resolution)

# Inclusive response, with the truncated Gaussian fit attached.
h_response_incl = new_hist("h_jet_response_incl", RESP_TITLE, RESP_NBINS, RESP_MIN, RESP_MAX)
fill(h_response_incl, response)
incl_summary = summarize(response, h_response_incl)

# ─────────────────────────────────────────────────────────────────────────
# 6. Response binned in (GenJet pT, |eta|).
#    "All" is the eta-inclusive slice; the numbered tags are the |eta| bins.
#    Each (pT, eta) cell keeps its own response distribution — those are the
#    distributions the fits are read off, so they are written out too and can
#    be inspected directly when a summary point looks odd.
# ─────────────────────────────────────────────────────────────────────────
eta_slices = [("All", 0.0, ETA_EDGES[-1], f"|#eta^{{gen}}| < {ETA_EDGES[-1]:g}")]
for j in range(len(ETA_EDGES) - 1):
    lo, hi = ETA_EDGES[j], ETA_EDGES[j + 1]
    eta_slices.append((str(j), lo, hi, f"{lo:g} #leq |#eta^{{gen}}| < {hi:g}"))

response_dists = {}   # (pt index, eta tag) -> TH1
profiles = {}         # eta tag -> dict of profile TH1s
summaries = {}        # (pt index, eta tag) -> summarize() dict

for tag, elo, ehi, elabel in eta_slices:
    eta_mask = (gen_abseta >= elo) & (gen_abseta < ehi)

    prof = {
        "response_median": new_profile(
            f"h_jet_response_median_eta{tag}",
            f"{elabel};GenJet p_{{T}} [GeV];median(R)", PT_EDGES),
        "response_fit": new_profile(
            f"h_jet_response_fit_eta{tag}",
            f"{elabel};GenJet p_{{T}} [GeV];fitted #mu of R", PT_EDGES),
        "resolution_fit": new_profile(
            f"h_jet_resolution_fit_eta{tag}",
            f"{elabel};GenJet p_{{T}} [GeV];#sigma_{{R}} / median(R)", PT_EDGES),
        "resolution_quantile": new_profile(
            f"h_jet_resolution_quantile_eta{tag}",
            f"{elabel};GenJet p_{{T}} [GeV];#sigma_{{R}} / median(R)", PT_EDGES),
    }
    profiles[tag] = prof

    for i in range(len(PT_EDGES) - 1):
        plo, phi = PT_EDGES[i], PT_EDGES[i + 1]
        sel = eta_mask & (gen_pt >= plo) & (gen_pt < phi)
        vals = response[sel]

        h = new_hist(f"h_jet_response_pt{i}_eta{tag}",
                     f"{elabel}, {pt_bin_label(i)}" + RESP_TITLE,
                     RESP_NBINS, RESP_MIN, RESP_MAX)
        fill(h, vals)
        response_dists[(i, tag)] = h

        s = summarize(vals, h)
        summaries[(i, tag)] = s
        if "median" not in s:
            continue

        set_point(prof["response_median"], i + 1, s["median"], s["median_err"])
        # Both widths are divided by the *median* rather than each by its own
        # centre, so the two estimators differ only in the numerator and can be
        # read against each other directly.
        set_point(prof["resolution_quantile"], i + 1,
                  s["sigma_eff"] / s["median"],
                  ratio_err(s["sigma_eff"], s["sigma_eff_err"], s["median"], s["median_err"]))
        if "sigma" in s:
            set_point(prof["response_fit"], i + 1, s["mu"], s["mu_err"])
            set_point(prof["resolution_fit"], i + 1,
                      s["sigma"] / s["median"],
                      ratio_err(s["sigma"], s["sigma_err"], s["median"], s["median_err"]))

# ─────────────────────────────────────────────────────────────────────────
# 7. MET along and across the Z. In Z->mumu the true MET is ~0 and the
#    dimuon q_T is measured far better than the hadronic recoil that has to
#    balance it, so MET is split along q_hat = q_T/|q_T|:
#      MET_par  = MET . q_hat. For a recoil response R, MET_par = (R - 1) q_T:
#                 an under-measured recoil leaves MET pointing against the Z
#                 (towards the recoil, where energy was lost). Its median gives
#                 R = 1 + median(MET_par)/<q_T> (the MPF response) and its width
#                 the hadronic recoil resolution.
#      MET_perp = (MET x q_hat)_z. Nothing physical points this way, so it is
#                 centred on 0 and its width is the pileup / underlying-event
#                 noise.
#    Unlike reco - gen MET (section 3), both are signed and need no gen
#    information. Widths are the quantile ones, (q84 - q16)/2: with only
#    ~100-300 events in the high-q_T bins the truncated fit locks onto spikes.
#    They are plotted in GeV, not divided by R, because R is small and noisy at
#    the few-GeV q_T where most events sit (0.59 for PF, 0.15 for Puppi in the
#    0-10 GeV bin), which would inflate exactly the best-populated bins.
#    The Z selection only feeds these histograms; the jets and the MET above
#    use every event.
# ─────────────────────────────────────────────────────────────────────────
M_Z = 91.1876
MU_PT_LEAD, MU_PT_SUB, MU_ABSETA, MU_ISO, MZ_WINDOW = 27.0, 20.0, 2.4, 0.15, 15.0
MET_TYPES = [("pf", "PF"), ("puppi", "Puppi")]   # key in histogram names, NanoAOD prefix
# TLatex gives a subscripted #perp no width, so whatever follows is drawn on
# top of it; the space inside the braces gives it one. #parallel is fine as is.
MET_COMP_LABEL = {"par": "MET_{#parallel}", "perp": "MET_{#perp }"}
# 5 GeV bins: MET_par/perp are ~30 GeV wide here, 98% of events within +-90 GeV.
MET_COMP_NBINS, MET_COMP_MIN, MET_COMP_MAX = 60, -150.0, 150.0
MET_AXES = [  # name, bin edges, x-axis title, bin label
    ("qt", QT_EDGES, "q_{T}^{#mu#mu} [GeV]", "{lo:g} #leq q_{{T}} < {hi:g} GeV"),
    ("npv", NPV_EDGES, "Good primary vertices", "{lo:g} #leq N_{{PV}} < {hi:g}"),
]


def select_z_mumu(ev):
    """Z->mumu candidate per event: (has_z, q_x, q_y), q_T being the dimuon
    transverse momentum. Two tight, isolated, opposite-sign muons; of several
    pairs, the one closest to M_Z."""
    good = (ev["Muon_tightId"] & (ev["Muon_pfRelIso04_all"] < MU_ISO)
            & (abs(ev["Muon_eta"]) < MU_ABSETA) & (ev["Muon_pt"] > MU_PT_SUB))
    mu = ak.zip({"pt": ev["Muon_pt"][good], "eta": ev["Muon_eta"][good],
                 "phi": ev["Muon_phi"][good], "q": ev["Muon_charge"][good]})
    a, b = ak.unzip(ak.combinations(mu, 2))
    px = a.pt * np.cos(a.phi) + b.pt * np.cos(b.phi)
    py = a.pt * np.sin(a.phi) + b.pt * np.sin(b.phi)
    pz = a.pt * np.sinh(a.eta) + b.pt * np.sinh(b.eta)
    energy = a.pt * np.cosh(a.eta) + b.pt * np.cosh(b.eta)   # muon mass neglected
    mass = np.sqrt(np.maximum(energy ** 2 - px ** 2 - py ** 2 - pz ** 2, 0.0))
    ok = ((a.q * b.q < 0) & (np.maximum(a.pt, b.pt) > MU_PT_LEAD)
          & (abs(mass - M_Z) < MZ_WINDOW))
    best = ak.argmin(ak.where(ok, abs(mass - M_Z), np.inf), axis=1, keepdims=True)
    has_z = ak.to_numpy(ak.any(ok, axis=1))
    qx = ak.to_numpy(ak.fill_none(ak.firsts(px[best]), 0.0))
    qy = ak.to_numpy(ak.fill_none(ak.firsts(py[best]), 0.0))
    return has_z, qx, qy


def project_on_qt(met_pt, met_phi, qx, qy):
    """(MET_par, MET_perp) relative to the q_T direction, per event."""
    qt = np.hypot(qx, qy)
    mx, my = met_pt * np.cos(met_phi), met_pt * np.sin(met_phi)
    return (mx * qx + my * qy) / qt, (mx * qy - my * qx) / qt


has_z, all_qx, all_qy = select_z_mumu(events)
z_qx, z_qy = all_qx[has_z], all_qy[has_z]
z_qt = np.hypot(z_qx, z_qy)
z_axis_values = {"qt": z_qt,
                 "npv": ak.to_numpy(events["PV_npvsGood"])[has_z].astype(np.float64)}

met_inclusive = {}   # (met key, comp) -> TH1
met_dists = {}       # (met key, comp, axis, bin index) -> TH1
met_profiles = {}    # (met key, axis) -> {"response", "sigma_par", "sigma_perp"} TH1s
met_summaries = {}   # (met key, axis, bin index) -> dict

for key, prefix in MET_TYPES:
    par, perp = project_on_qt(ak.to_numpy(events[f"{prefix}MET_pt"])[has_z],
                              ak.to_numpy(events[f"{prefix}MET_phi"])[has_z], z_qx, z_qy)
    comps = {"par": par, "perp": perp}
    for comp, vals in comps.items():
        h = new_hist(f"h_{key}_met_{comp}", f";{MET_COMP_LABEL[comp]} [GeV];Events",
                     MET_COMP_NBINS, MET_COMP_MIN, MET_COMP_MAX)
        fill(h, vals)
        met_inclusive[(key, comp)] = h

    for axis, edges, xtitle, binfmt in MET_AXES:
        xvals = z_axis_values[axis]
        prof = {"response": new_profile(f"h_{key}_recoil_response_{axis}",
                                        f"{prefix} MET;{xtitle};Recoil response R", edges)}
        for comp in comps:
            prof[f"sigma_{comp}"] = new_profile(
                f"h_{key}_sigma_{comp}_{axis}",
                f"{prefix} MET;{xtitle};#sigma({MET_COMP_LABEL[comp]}) [GeV]", edges)
        met_profiles[(key, axis)] = prof

        for i in range(len(edges) - 1):
            lo, hi = edges[i], edges[i + 1]
            in_bin = (xvals >= lo) & (xvals < hi)
            s = {"n": int(in_bin.sum()),
                 "mean_qt": float(z_qt[in_bin].mean()) if in_bin.any() else 0.0}
            for comp, vals in comps.items():
                h = new_hist(f"h_{key}_met_{comp}_{axis}{i}",
                             f"{prefix} MET, {binfmt.format(lo=lo, hi=hi)}"
                             f";{MET_COMP_LABEL[comp]} [GeV];Events",
                             MET_COMP_NBINS, MET_COMP_MIN, MET_COMP_MAX)
                fill(h, vals[in_bin])
                met_dists[(key, comp, axis, i)] = h
                s[comp] = summarize(vals[in_bin], h, fit=False)
                if "median" in s[comp]:
                    set_point(prof[f"sigma_{comp}"], i + 1,
                              s[comp]["sigma_eff"], s[comp]["sigma_eff_err"])
            met_summaries[(key, axis, i)] = s
            if "median" in s["par"]:
                s["response"] = 1.0 + s["par"]["median"] / s["mean_qt"]
                set_point(prof["response"], i + 1, s["response"],
                          s["par"]["median_err"] / s["mean_qt"])

# ─────────────────────────────────────────────────────────────────────────
# 8. Drawing.
# ─────────────────────────────────────────────────────────────────────────
def draw_cms_label(size=0.04):
    cms = ROOT.TLatex()
    cms.SetNDC()
    cms.SetTextSize(size)
    cms.DrawLatex(0.12, 0.935, "#bf{CMS} #it{Simulation}")
    return cms  # keep alive


kept = []   # ROOT objects that must outlive the drawing calls


def draw_single(canvas, h, color, title=None):
    canvas.Clear()
    canvas.SetLogx(False)
    canvas.SetLogy(False)
    h.SetLineColor(color)
    h.SetLineWidth(2)
    if title is not None:
        h.SetTitle(title)
    h.Draw("hist")
    kept.append(draw_cms_label())
    canvas.Print(args.pdf)


def draw_overlay(canvas, hists, labels, header, ymin=None, ymax=None,
                 logx=False, normalize=False, hline=None, draw_opt="E1", subtitle=None):
    """Several curves on one pad with a legend — used both for the response
    distributions in pT bins and for the summary profiles per eta bin.
    `subtitle` is a list of lines drawn inside the pad spelling out what the y
    axis actually is, so the page does not need the script to explain it."""
    canvas.Clear()
    canvas.SetLogx(logx)
    canvas.SetLogy(False)
    canvas.SetLeftMargin(0.13)

    drawn = []
    for h, color in zip(hists, COLORS):
        c = h.Clone(h.GetName() + "_draw")
        c.SetDirectory(0)
        if normalize and c.Integral() > 0:
            c.Scale(1.0 / c.Integral())
        c.SetLineColor(color)
        c.SetMarkerColor(color)
        c.SetMarkerStyle(20)
        c.SetMarkerSize(0.8)
        c.SetLineWidth(2)
        c.SetTitle("")
        c.GetYaxis().SetTitleOffset(1.4)
        if logx:
            c.GetXaxis().SetMoreLogLabels()   # otherwise 20-400 GeV shows only "10^{2}"
            c.GetXaxis().SetNoExponent()
        drawn.append(c)

    # Empty (unfilled) profile bins sit at exactly 0 and would drag the y-range
    # to the floor, so the range is taken over filled bins only.
    filled = [c.GetBinContent(b) for c in drawn for b in range(1, c.GetNbinsX() + 1)
              if c.GetBinContent(b) != 0]
    if ymin is None:
        ymin = 0.0 if not filled else min(filled) * 0.8
    if ymax is None:
        # A single low-stat bin (typically the sparse HF/high-pT corners) can be
        # an order of magnitude above the rest and would squash everything else
        # into the bottom of the pad, so the auto-range follows the bulk and
        # lets a genuine outlier run off the top.
        ymax = 1.0 if not filled else min(max(filled) * 1.35,
                                          max(np.percentile(filled, 75) * 3.0, 1e-9))
    drawn[0].SetMinimum(ymin)
    drawn[0].SetMaximum(ymax)
    if normalize:
        drawn[0].GetYaxis().SetTitle("Normalized entries")

    for i, c in enumerate(drawn):
        c.Draw(draw_opt if i == 0 else draw_opt + " same")

    leg = ROOT.TLegend(0.58, 0.60, 0.90, 0.88)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.030)
    leg.SetHeader(header)
    for c, lbl in zip(drawn, labels):
        leg.AddEntry(c, lbl, "lp")
    leg.Draw()

    objs = [drawn, leg, draw_cms_label()]
    if subtitle:
        sub = ROOT.TLatex()
        sub.SetNDC()
        sub.SetTextSize(0.032)
        for k, line in enumerate(subtitle):
            sub.DrawLatex(0.18, 0.855 - 0.045 * k, line)
        objs.append(sub)
    if hline is not None:
        xax = drawn[0].GetXaxis()
        line = ROOT.TLine(xax.GetXmin(), hline, xax.GetXmax(), hline)
        line.SetLineStyle(2)
        line.SetLineColor(ROOT.kGray + 2)
        line.Draw()
        objs.append(line)
    kept.append(objs)
    canvas.Print(args.pdf)


canvas = ROOT.TCanvas("c", "", 800, 600)
canvas.Print(f"{args.pdf}[")

# -- the original three pages, unchanged --
draw_single(canvas, h_jet_res, ROOT.kBlue + 1)
draw_single(canvas, h_pf_met, ROOT.kRed + 1, title="PF MET")
draw_single(canvas, h_puppi_met, ROOT.kGreen + 2, title="Puppi MET")

# -- inclusive response with the truncated Gaussian on top --
canvas.Clear()
canvas.SetLogx(False)
canvas.SetLeftMargin(0.13)
h_response_incl.SetLineColor(ROOT.kBlue + 1)
h_response_incl.SetLineWidth(2)
h_response_incl.SetTitle("")
h_response_incl.Draw("hist")
if "fit" in incl_summary:
    incl_summary["fit"].SetLineColor(ROOT.kRed + 1)
    incl_summary["fit"].SetLineWidth(2)
    incl_summary["fit"].Draw("same")
leg = ROOT.TLegend(0.55, 0.62, 0.90, 0.88)
leg.SetBorderSize(0)
leg.SetFillStyle(0)
leg.SetTextSize(0.030)
leg.AddEntry(h_response_incl, "R, all gen-matched jets", "l")
if "median" in incl_summary:
    leg.AddEntry(0, f"median(R) = {incl_summary['median']:.3f}", "")
if "sigma" in incl_summary:
    leg.AddEntry(incl_summary["fit"],
                 f"truncated fit: #mu = {incl_summary['mu']:.3f}, #sigma_{{R}} = {incl_summary['sigma']:.3f}", "l")
    leg.AddEntry(0, f"#sigma_{{R}}/median(R) = {incl_summary['sigma'] / incl_summary['median']:.3f}", "")
leg.Draw()
kept.append([leg, draw_cms_label()])
canvas.Print(args.pdf)

# -- response in pT bins, eta-inclusive. Only the eta-inclusive slice gets its
#    own page; the per-eta response distributions are still written to the ROOT
#    file, and the eta dependence is on the two summary pages below.
pt_labels = [pt_bin_label(i) for i in range(len(PT_EDGES) - 1)]
hists = [response_dists[(i, "All")] for i in range(len(PT_EDGES) - 1)]
keep = [(h, lbl) for h, lbl in zip(hists, pt_labels) if h.GetEntries() >= args.min_bin_entries]
if keep:
    draw_overlay(canvas, [h for h, _ in keep], [lbl for _, lbl in keep],
                 eta_slices[0][3], normalize=True, draw_opt="hist")

# -- summary vs pT, all eta slices overlaid, one page each --
eta_labels = [elabel for _, _, _, elabel in eta_slices]
res_key = f"resolution_{args.resolution_estimator}"

draw_overlay(canvas, [profiles[t]["response_median"] for t, _, _, _ in eta_slices],
             eta_labels, "Median jet response", logx=True, hline=1.0,
             subtitle=[f"median of R = {PT_LABEL} / p_{{T}}^{{gen}}",
                       "per (p_{T}^{gen}, |#eta^{gen}|) bin"])
draw_overlay(canvas, [profiles[t][res_key] for t, _, _, _ in eta_slices],
             eta_labels, "Jet p_{T} resolution", logx=True, ymin=0.0,
             subtitle=RESOLUTION_SUBTITLE)

# -- MET along / across the Z (section 7), PF and Puppi overlaid. The inclusive
#    pages take their y range from the peak, which draw_overlay's outlier-robust
#    auto range would clip.
met_labels = [f"{prefix} MET" for _, prefix in MET_TYPES]
z_line = "Z#rightarrow#mu#mu events"
width_line = "#sigma = (q_{{84}} - q_{{16}})/2 of {}"
for comp, meaning in (("par", "along q_{T}^{#mu#mu}: hadronic recoil"),
                      ("perp", "across q_{T}^{#mu#mu}: noise")):
    hs = [met_inclusive[(key, comp)] for key, _ in MET_TYPES]
    draw_overlay(canvas, hs,
                 [f"{lbl}  #mu={h.GetMean():.1f}, RMS={h.GetRMS():.1f}" for h, lbl in zip(hs, met_labels)],
                 MET_COMP_LABEL[comp], ymin=0.0, ymax=1.35 * max(h.GetMaximum() for h in hs),
                 draw_opt="hist", subtitle=[z_line, f"MET {meaning}"])


def met_curves(axis, name):
    return [met_profiles[(key, axis)][name] for key, _ in MET_TYPES]


draw_overlay(canvas, met_curves("qt", "response"), met_labels, "Recoil response", hline=1.0,
             subtitle=[z_line, "R = 1 + median(MET_{#parallel}) / <q_{T}>"])
for comp in ("par", "perp"):
    draw_overlay(canvas, met_curves("qt", f"sigma_{comp}"), met_labels,
                 f"{MET_COMP_LABEL[comp]} resolution", ymin=0.0,
                 subtitle=[z_line, width_line.format(MET_COMP_LABEL[comp])])
draw_overlay(canvas, met_curves("npv", "sigma_perp"), met_labels,
             f"{MET_COMP_LABEL['perp']} vs. pileup",
             ymin=0.0, subtitle=[z_line, width_line.format(MET_COMP_LABEL["perp"])])

canvas.Print(f"{args.pdf}]")

# ─────────────────────────────────────────────────────────────────────────
# 9. Write everything out and print the summary tables.
# ─────────────────────────────────────────────────────────────────────────
out = ROOT.TFile(args.output, "RECREATE")
for h in [h_jet_res, h_pf_met, h_puppi_met, h_gen_met,
          h_pf_met_res, h_puppi_met_res, h_response_incl]:
    h.Write()
for h in response_dists.values():
    h.Write()
for prof in profiles.values():
    for h in prof.values():
        h.Write()
for h in list(met_inclusive.values()) + list(met_dists.values()):
    h.Write()
for prof in met_profiles.values():
    for h in prof.values():
        h.Write()
out.Close()

print(f"\nJet resolution:       mean={jet_resolution.mean():.3f}, std={jet_resolution.std():.3f}")
gen_met = ak.to_numpy(events["GenMET_pt"])
print(f"PF MET:               mean={h_pf_met.GetMean():.3f} GeV, RMS={h_pf_met.GetRMS():.3f} GeV")
print(f"Puppi MET:            mean={h_puppi_met.GetMean():.3f} GeV, RMS={h_puppi_met.GetRMS():.3f} GeV")
print(f"GenMET:               mean={gen_met.mean():.3f} GeV, median={np.median(gen_met):.3f} GeV, "
      f"{100.0 * np.mean(gen_met < 1.0):.1f}% below 1 GeV "
      f"(Z->ll has no prompt neutrinos, hence comparing reco MET directly)")
print(f"PF MET - GenMET:      mean={pf_met_resolution.mean():.3f} GeV, std={pf_met_resolution.std():.3f} GeV")
print(f"Puppi MET - GenMET:   mean={puppi_met_resolution.mean():.3f} GeV, std={puppi_met_resolution.std():.3f} GeV")

print(f"\nJet response, |eta^gen| < {ETA_EDGES[-1]:g} "
      f"(width/median; '-' = fewer than {args.min_bin_entries} jets in the bin)")
print(f"{'pT bin [GeV]':<16} {'N':>8} {'median':>9} {'fit mu':>9} "
      f"{'sig_fit/med':>12} {'sig_eff/med':>12}")
for i in range(len(PT_EDGES) - 1):
    s = summaries[(i, "All")]
    label = (f">{PT_EDGES[i]:g}" if i == len(PT_EDGES) - 2
             else f"{PT_EDGES[i]:g}-{PT_EDGES[i + 1]:g}")
    if "median" not in s:
        print(f"{label:<16} {s['n']:>8} {'-':>9} {'-':>9} {'-':>12} {'-':>12}")
        continue
    fit_mu = f"{s['mu']:.4f}" if "sigma" in s else "-"
    fit_rel = f"{s['sigma'] / s['median']:.4f}" if "sigma" in s else "-"
    print(f"{label:<16} {s['n']:>8} {s['median']:>9.4f} {fit_mu:>9} "
          f"{fit_rel:>12} {s['sigma_eff'] / s['median']:>12.4f}")

n_overflow = int(np.sum(gen_pt >= PT_EDGES[-1]))
if n_overflow:
    print(f"\nNOTE: {n_overflow} jets are above the top pT edge ({PT_EDGES[-1]:g} GeV) and fall "
          f"outside every bin — the last bin is not actually open-ended. Raise --pt-bins.")

print(f"\nMET along/across q_T: {len(z_qt)} Z->mumu events of {len(events)} "
      f"(tight, pfRelIso04 < {MU_ISO:g}, |eta| < {MU_ABSETA:g}, opposite sign, "
      f"pT > {MU_PT_LEAD:g}/{MU_PT_SUB:g} GeV, |m - M_Z| < {MZ_WINDOW:g} GeV)")
for key, prefix in MET_TYPES:
    print(f"\n{prefix} MET vs q_T [GeV] (R = 1 + median(par)/<q_T>, sigma = (q84-q16)/2; "
          f"'-' = fewer than {args.min_bin_entries} events)")
    print(f"{'q_T bin':<12} {'N':>7} {'<q_T>':>7} {'med par':>8} {'med perp':>9} {'R':>7} "
          f"{'sig par':>8} {'sig perp':>9}")
    for i in range(len(QT_EDGES) - 1):
        s = met_summaries[(key, "qt", i)]
        label = f"{QT_EDGES[i]:g}-{QT_EDGES[i + 1]:g}"
        if "median" not in s["par"]:
            print(f"{label:<12} {s['n']:>7} " + " ".join(f"{'-':>{w}}" for w in (7, 8, 9, 7, 8, 9)))
            continue
        print(f"{label:<12} {s['n']:>7} {s['mean_qt']:>7.1f} {s['par']['median']:>8.2f} "
              f"{s['perp']['median']:>9.2f} {s['response']:>7.3f} "
              f"{s['par']['sigma_eff']:>8.2f} {s['perp']['sigma_eff']:>9.2f}")

n_qt_overflow = int(np.sum(z_qt >= QT_EDGES[-1]))
if n_qt_overflow:
    print(f"\nNOTE: {n_qt_overflow} Z events are above the top q_T edge ({QT_EDGES[-1]:g} GeV) "
          f"and fall in no q_T bin (they are still in the inclusive MET_par/perp histograms).")

print(f"\nPlots saved to {args.pdf}")
print(f"Histograms saved to {args.output}")
