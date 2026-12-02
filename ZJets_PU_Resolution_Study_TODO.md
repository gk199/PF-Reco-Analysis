# Z+jets (PU): Nominal vs. Timing PF Jet/MET Resolution

Compare jet and MET resolution between nominal PF and the 3 ns `seedTiming` PF (Option 2, HB-only) on Z+jets MC with Run 3 pileup, and later on Run 3 Z→μμ data. Pipeline table and plotting commands: README, "Z+jets Jet/MET Resolution".

**Status (2026-12-01):** MC done for both variants ([Results](#results)). Open items in [To do](#to-do).

## Samples
Every variant is re-reco'd from the same 50 GEN-SIM-RAW files, so only the PF clustering differs. Under `/eos/user/g/gkopp/PF_ZJetsPU/`:

| Variant | Re-reco (AODSIM) | NanoAOD |
|---|---|---|
| nominal (`original`) | `reco_nominal/` (2026-08-05) | `nano_nominal/` |
| `seedTiming`, 3 ns | `reco_seedTiming3ns/` (2026-11-26) | `nano_seedTiming3ns/` (2026-11-30) |

`*_timing3ns` and `*_timing3ns_allDets` (2026-08) used an outdated timing algorithm; don't use them. Their plots are in `JetMET_Resolution/old_2026-08/`.

**MC:** Pythia8 LO Drell-Yan (`ffbar2gmZ`, m(ll) > 40 GeV, Z → ee/μμ), CP5, 13.6 TeV; `Run3_2025`, `auto:phase1_2025_realistic`; pileup `Run3_Flat55To75_PoissonOOTPU`; 50 × 1000 events. Jets come only from the parton shower, so q_T is low (median ~13 GeV).

## After a sample is re-reco'd
For a new PF variant in MC, or for the Run 3 data, which arrives already re-reco'd. **[data]** marks what differs for data.

Setup: `cmsenv` in `CMSSW_15_0_6/src`, and a proxy (`voms-proxy-init --rfc --voms cms --valid 172:00`, or `export X509_USER_PROXY=$HOME/.x509up_u101898`).

1. **Validate the re-reco output.** Every file opens with the expected events (1000 per MC job). A size check misses right-sized but unreadable files.
   ```python
   import uproot
   d = "/eos/user/g/gkopp/PF_ZJetsPU/reco_<variant>/"
   for i in range(50):
       f = f"{d}ZJetsPU_AOD_job{i}.root"
       try: print(f, uproot.open(f)["Events"].num_entries)
       except Exception as e: print(f, "BAD:", e)
   ```
   **[data]** Needs full AOD/RECO content; the reduced `pf_only` outputs can't go through NanoAOD.
2. **Write the input list in numeric order.** Outputs are named by `$(ProcId)`, so line N must be job N:
   ```bash
   cd PF-Reco-Analysis/Condor; V=seedTiming3ns
   for i in $(seq 0 49); do echo "root://eosuser.cern.ch//eos/user/g/gkopp/PF_ZJetsPU/reco_$V/ZJetsPU_AOD_job$i.root"; done > input_files_reco_$V.txt
   ```
3. **Submit one NanoAOD test job:** `./submit_zjetsNano.sh -t input_files_reco_$V.txt /eos/user/g/gkopp/PF_ZJetsPU/nano_$V`. Check that `logs/zjetsNano_job_0.out` ends with "finished successfully", and that the file has 1000 events and the same branches as `nano_nominal`. There is no `MET_pt`; the scripts use `PFMET_*` and `PuppiMET_*`. Takes ~20 min with queue time.
4. **Submit the full batch:** the same command without `-t`. ⚠️ Never resubmit a subset: `$(ProcId)` restarts at 0, so a partial list overwrites good files with the wrong inputs.
5. **Validate the NanoAOD** with the step-1 snippet on `nano_$V/ZJetsPU_NANO_job{i}.root`. The plotting script doesn't skip bad files.
6. **Make the histograms:**
   ```bash
   cd ../JetMET_Resolution
   python3 plot_jetmet_resolution.py --input "/eos/user/g/gkopp/PF_ZJetsPU/nano_$V/*.root" --output resolution_$V.root --pdf resolution_$V.pdf
   ```
   Expect 50 000 events, ~22067 jets and 7342 Z→μμ events. **[data]** Needs a `--data` mode (not written yet).
7. **Compare to nominal**, and read the response-agreement warning in the printout first:
   ```bash
   python3 compare_jetmet_resolution.py --nominal resolution_nominal.root --timing resolution_$V.root \
       --labels 3ns --met-types pf puppi --eta-slices all --output resolution_nominal_vs_timing.pdf
   ```
8. **Record the results** below and move outdated plots to `JetMET_Resolution/old_<date>/`.

## Reference

**Generation** (CRAB, in `/afs/cern.ch/work/g/gkopp/2025_ParticleFlow/MC_Generation/CMSSW_15_0_6/src`, fragment `Configuration/Generator/python/ZJets_pythia8_cfi.py`):
```bash
cmsDriver.py Configuration/Generator/python/ZJets_pythia8_cfi.py --mc \
    --step GEN,SIM,DIGI,L1,DIGI2RAW --era Run3_2025 --geometry DB:Extended \
    --conditions auto:phase1_2025_realistic --beamspot Realistic25ns13p6TeVEarly2022Collision \
    --pileup Run3_Flat55To75_PoissonOOTPU \
    --pileup_input "das:/MinBias_TuneCP5_13p6TeV-pythia8/Run3Winter25GS-Winter25PU_correctBS_142X_mcRun3_2025_realistic_v4-v1/GEN-SIM" \
    --eventcontent RAWSIM --datatier GEN-SIM-RAW --fileout "file:ZJetsPU_GEN-SIM-RAW.root" \
    --python_filename "ZJetsPU_cfg.py" --nThreads 4 -n 1000 --no_exec
```
CRAB (`ZJetsPU/crabConfig.py`): `PrivateMC`, 1000 events/job × 50, `numCores = 4` (must equal `--nThreads`), 8000 MB, `maxJobRuntimeMin = 480` (jobs take up to 4 h; the default cap killed 24/50), output to T2_US_Wisconsin. The re-reco input list is `Condor/input_files_zjets.txt`.

**Re-reco** (`HLT:Fake2,RAW2DIGI,L1Reco,RECO` → AODSIM, `MyPFStudy_ZJetsPU_RECO_condor.py`). `HLT:Fake2` is a pass-through menu: NanoAOD needs `TriggerResults::HLT`, which generation didn't produce.
```bash
# install the PF variant first (README, "Full Details": "Reverting back to the original ones" for nominal, Option 2 for seedTiming), then:
cd Condor
./submit_zjetsReco.sh -t input_files_zjets.txt /eos/user/g/gkopp/PF_ZJetsPU/reco_<variant>   # test job
./submit_zjetsReco.sh    input_files_zjets.txt /eos/user/g/gkopp/PF_ZJetsPU/reco_<variant>   # all 50
```
About 5 h per job (`tomorrow`, 4000 MB). Don't rebuild or switch variants while jobs run: they load this area's libraries.

**NanoAOD** (`PAT,NANO`, `MyPFStudy_ZJetsPU_NANO_condor.py`, `nanoSequenceMC`). `run_zjetsNano_job.sh` retries both xrdcp transfers, stages the input locally, deletes partial outputs, and staggers job starts over 120 s. These were added after EOS failures when all 50 jobs hit it at once.

**Histograms** (`plot_jetmet_resolution.py`):
- Jets are matched by `Jet_genJetIdx`, with GenJet pT > 20 GeV. GenJets within ΔR < 0.4 of a dressed gen lepton are dropped (72% are the Z leptons). This is done at gen level so every variant drops the same jets.
- R = pT_reco/pT_gen, using the JEC-corrected `Jet_pt` (`--raw-jets` for raw). The JEC over-corrects here (median R 1.19), so resolution = σ_R/median(R), comparable only where the variants' medians agree.
- Bins: pT edges 20/30/40/60 GeV; |η| edges 1.3/2.5/3.0. Width: truncated Gaussian fit or quantile (q84 − q16)/2, chosen with `--resolution-estimator`. The fit is unstable in sparse cells.
- Reco MET has a ~40 GeV offset at this pileup; only the nominal/timing difference is meaningful.
- MET∥/MET⊥ use a reco Z→μμ selection: tight muons, `pfRelIso04_all < 0.15`, |η| < 2.4, opposite sign, pT > 27/20 GeV, |m − M_Z| < 15 GeV, the pair closest to M_Z. MET is projected along q_T (MET∥ = (R − 1)·q_T, the recoil) and across it (MET⊥, pileup noise), with quantile widths in GeV. This part needs no gen information.

**Comparison** (`compare_jetmet_resolution.py`): 8 headline pages, then backup pages:
1. jet (reco−gen)/gen
2. σ_R/median(R) vs. pT
3. PF MET
4. Puppi MET
5. MET∥
6. MET⊥
7. σ(MET∥) vs. q_T
8. σ(MET⊥) vs. q_T

Options: `--core-only`, `--eta-slices`, `--met-types`, `--resolution-estimator`, `--normalize`; several thresholds with `--timing a.root b.root --labels 1ns 3ns`. It flags bins where the median response differs by more than 1%.

## Results
**seedTiming 3 ns vs. nominal (2026-11-30):** 50k events each, 22067 vs. 22066 jets, the same 7342 Z→μμ events.
- Jet response agrees within 1% in every (pT, |η|) bin.
- Jet resolution: inclusive RMS ratio 0.9998. Quantile widths agree within ±1.3% everywhere; the largest difference is barrel 40-60 GeV. The fit ratios swing 0.92–1.04 in the barrel from fit instability.
- PF MET: response within 1% except q_T 10-20 GeV (−1.9%). σ(MET∥) and σ(MET⊥) within ±0.8% per q_T bin; σ(MET⊥) within ±0.5% per N_PV bin.
- Puppi MET within ~1.3%, except the 97-event 100-150 GeV bin (response +3.2%, σ(MET∥) +4.1%).

**Conclusion:** the 3 ns seed-timing cut changes jet and MET performance by ≲1%, at the level of the statistical scatter. Many bins are identical because the cut only acts on HB seeds with a valid time (rechit time is −999 below ~5 GeV) that are more than 3 ns from the group's leading seed.

The August sample, made before the HB-only gate and the 2026-10-15 rewrite, showed HE/transition response shifts of a few % and an apparent resolution degradation. Both came from the outdated algorithm.

## Run 3 data: Z→μμ
`/Muon/Run2022G-ZMu-PromptReco-v1/RAW-RECO`, re-reco'd by a student with both PF variants and selected with `PassZmumuSelection` (Run3-HCAL-LLP-Analysis `EventHelper.cxx`). It enters at step 1 of the checklist. Still missing:
- [ ] The student's re-reco path; check it has full AOD/RECO content.
- [ ] A data NanoAOD config: `nanoSequence`, no `miniAOD_customizeAllMC`, `NANOAOD` tier, the 2022 era and a data GlobalTag matching the re-reco.
- [ ] A `--data` mode in `plot_jetmet_resolution.py` (MET∥/MET⊥ only), and a data label in `compare_jetmet_resolution.py`.
- [ ] Matching events between variants by (run, lumi, event).

Compare nominal vs. timing within each sample; data and MC differ in era, trigger, pileup and selection.

## To do
- [ ] `--z-selection {inclusive,zjets}` in `plot_jetmet_resolution.py`, then plots with both selections.
  - First confirm from `EventHelper.cxx` whether the jet loop rejects at the first barrel jet that isn't back-to-back, and what `IsMuonIsolatedTight` cuts.
  - First look on MC, with those details assumed: 2733 of 7197 Z events pass, the same events in both variants. The median q_T is still ~10 GeV, since the passing jet is often from pileup.
- [ ] Decide whether `--resolution-estimator quantile` becomes the default.
- [ ] Add `xrdcp_retry` to `run_zjetsReco_job.sh`.
- [ ] Name NanoAOD outputs from the input filename, not `$(ProcId)`.
