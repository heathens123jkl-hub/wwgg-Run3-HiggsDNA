# HH → WWγγ | Run 3 HiggsDNA

Use branch **wwgg-run3-20261229** for nominal sample studies. This standalone snapshot is based on [CMS HiggsDNA at 8c6273a](https://gitlab.cern.ch/cms-analysis/general/HiggsDNA/-/tree/8c6273a1df6b55888756472755ca5931a66a3c52) with the WWγγ workflow. The historical production on main uses different settings. Keep the output directories separate.

**The launcher defaults to no b veto.** The tau veto and Jet Veto Map stay enabled. The Run 2 bbγγ killer is still under consideration and is absent here. Samples made with the default settings can overlap with bbγγ. Use these samples for studies until the overlap strategy and outstanding scale factors (SFs) are confirmed.

## Run on lxplus

Use a fresh Python 3.12 environment with CMS CVMFS and EOS access. Start from a shell with conda available. Keep the checkout, environment and cache on EOS.

```bash
source /cvmfs/cms.cern.ch/cmsset_default.sh
export X509_USER_PROXY="/tmp/x509up_u$(id -u)"
voms-proxy-init --voms cms --valid 24:00
unset PYTHONPATH PYTHONHOME
export WORK="/eos/home-${USER:0:1}/$USER/WWyy/run3_wwgg_dec29"
export XDG_CACHE_HOME="$WORK/cache" PIP_CACHE_DIR="$WORK/cache/pip" TMPDIR="$WORK/tmp"
export CONDA_PKGS_DIRS="$WORK/cache/conda"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$WORK" "$TMPDIR" "$PIP_CACHE_DIR"
cd "$WORK"
git clone --single-branch --branch wwgg-run3-20261229 https://github.com/heathens123jkl-hub/wwgg-Run3-HiggsDNA.git HiggsDNA
cd HiggsDNA
git rev-parse HEAD
conda create -y -p "$WORK/env" python=3.12 pip
export PATH="$WORK/env/bin:$PATH"
python --version
python -m pip install -e .
python -m pip check
python -m unittest discover -s tests -v
```

Download the corrections once from the checkout root. These files are external to Git. Stop if a target fails and check its log before processing events.

```bash
(
  set -e
  for target in GoldenJSON PU SS-IJazZ SS MuonScaRe Flows HggPhotonIDMVA DiphotonIDMVA JetMET LooseMva TriggerSF PreselSF eVetoSF muonSF electron
  do
    echo "Fetching $target"
    python -m higgs_dna.scripts.pull_files --target "$target" --use-xrdcp
  done
)
```

For 2024 with an active b-tag decision, also run `python -m higgs_dna.scripts.pull_files --target bTag --use-xrdcp`.

### First jobs

Run these from the repository root. Each command needs a **new** output directory.

```bash
python run_wwgg.py --kind mc --era 2024 --nano 15 --samples production/wwgg/example_mc.json --out "$WORK/mc_test" --max-chunks 1 --b-veto off
python run_wwgg.py --kind data --era 2024 --nano 15 --samples production/wwgg/example_data.json --out "$WORK/data_test" --max-chunks 3 --b-veto off
```

For your own sample, copy the example JSON and replace the single dataset name and file list. Use absolute paths or XRootD URLs. Match the actual sample type, era and NanoAOD version. Omit `--max-chunks` to process the full list. Use `--prepare-only` to inspect the generated configuration without starting Coffea. The launcher runs the iterative executor with 5,000 MC or 30,000 data events per chunk.

| Era argument | Data NanoAOD | MC NanoAOD |
|---|---|---|
| 2022preEE, 2022postEE | 12 | 12 or 13 |
| 2023preBPix, 2023postBPix | 12 | 12 or 13 |
| 2024 | 15 | 15 |

The table lists accepted configurations. Pilot coverage varies by sample. There is no 2025 or 2026 fallback. The common Era2022_v1 metaconditions label is shared across years. The dataset year in analysis.json selects the era.

### Choosing the b veto

| Launcher option | Effect |
|---|---|
| `--b-veto off` | Skip the WP evaluation. Keep tagged events. The b_veto flag is a false placeholder. Jet discriminator features remain available. |
| `--b-veto store_only` | Evaluate and save b_veto without rejecting events. Use this for tagged vs untagged comparisons. |
| `--b-veto apply` | Reject events with at least one tagged selected jet. |

For direct HiggsDNA JSONs set `wwgg_corrections.b_veto` explicitly. Omitting the key retains the legacy processor default of apply. The launcher always writes the key. For store_only and apply, jets must have pT > 30 GeV and |η| < 2.5. The 2024 test uses UParT Tight (score ≥ 0.4648, checked against the BTV payload). For 2022–23 these two modes require explicit `--allow-test-wp` and use a **runtime-only** RobustParT threshold of 0.5. Do not use that placeholder for physics yields.

## Changes and nominal corrections

- [WWgg processor](higgs_dna/workflows/WWgg.py) requires a single explicit era. MC generator weights are summed before the Jet Veto Map. Data use the certified luminosity mask, event filters and trigger. MC use trigger SFs with the trigger decision disabled.
- The diphoton selection uses classical_noIso with pT/mγγ cuts and both photon MVA IDs > −0.7. The 2022postEE EE leak veto covers photons and electrons. The HHbbgg jet pT thresholds in the three |η| regions bounded by 2.5, 3.0 and 4.7 are 20/50/50 GeV in 2022–23 and 20/50/20 GeV in 2024.
- FH requires zero selected leptons and at least four jets. SL requires one lepton with no minimum jet count by default. FL requires at least two leptons. The electron–photon Z veto is saved for later selection. See [postprocessing cuts](higgs_dna/tools/wwgg_event_cuts.py).
- [Registry](higgs_dna/systematics/registry.py) and [MET adapter](higgs_dna/tools/wwgg_official_met.py) provide data JEC, MC JEC/JER, Type-1 PUPPI MET, XY and object momentum propagation. Data use photon and electron scale corrections. MC use photon and electron smearing and photon flow corrections. Both use MuonScaRe_PT10.
- MC weights include pileup, TriggerSF, LoosePhoIDSF, ElectronVetoSF (photon electron veto), PreselSF, ElectronIdSFLoose, ElectronRecoSF, MuonIdMediumSF and MuonIsoLooseSF_IdMedium. The false jme, jer and lepton_sf flags disable the older WWgg backend to avoid applying registry corrections twice.

## Missing SFs and open decisions

| Item | Status |
|---|---|
| Extra tight-lepton efficiency | No dedicated SF for the prompt-MVA selection (electron ≥ 0.30, muon ≥ 0.50) or extra mini-isolation cuts. v12/v13 read mvaTTH and v15 reads promptMVA. Confirm the full selection and SF denominators with bbWW, including low-pT coverage, before adding factors. |
| Tau veto | Enabled with the same [provisional DeepTau config](production/wwgg/tau_veto_2024.json) across eras. Year-specific WPs and overlap removal await ττγγ confirmation. No tau-veto efficiency SF. |
| b veto | No b-tag or b-veto efficiency SF. The WP choice and bbγγ rejection strategy are open. |
| Systematics | Only nominal jobs are configured. The full uncertainty loop is pending. |

## Check the output

Inspect samples.json, analysis.json, command.json and run.log in the output directory. Check the Coffea cutflow even if the process exits successfully. Small data tests can select zero events. Check the Parquet metadata keys wwgg_era, wwgg_corrections and wwgg_b_veto_mode before merging. Do not mix modes. The b_veto_applied column alone cannot distinguish off from store_only.

For MC, weight includes the signed generator weight and nominal correction factors. weight_central contains the correction product. Individual components use the sf_component_ prefix. Apply cross section and luminosity normalization separately using the full input generator-weight sum. Count each input chunk once, including chunks with zero selected events. No DD or GGJets fit factors are applied here.

The December 29 lepton momentum comparison used **b veto applied**. Across 24 MC jobs the selected rows changed from 11,761 to 11,759. Three data jobs had six selected rows in total before and after. Two data jobs were empty in both runs. These are small runtime checks. The new off/store_only modes have local synthetic tests only. Repeat the smoke jobs above before scaling up.
