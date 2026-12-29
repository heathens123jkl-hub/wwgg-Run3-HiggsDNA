"""Build one reproducible nominal WWgg job and run the HiggsDNA CLI."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

from higgs_dna.tools.wwgg_smoke_wp import EARLY, temporary_config, validate_scope

ROOT = Path(__file__).resolve().parent


def build(kind, era, nano, name, folder, mode="off", allow_test_wp=False, maximum=None):
    wp = None
    if era in EARLY and mode != "off":
        if not allow_test_wp:
            raise ValueError("2022/23 b veto needs --allow-test-wp for runtime tests only")
        wp = temporary_config()
    validate_scope(era, nano, wp, kind, mode)
    data = kind == "data"
    if data:
        corr = ["Scale", "jec_Data" + era[:4], "MET_XY", "Electron_Scale_EGM", "MuonScaRe_PT10"]
    else:
        corr = ["Smearing", "jerc_jet", "MET_XY", "Pileup", "TriggerSF",
                "LoosePhoIDSF", "ElectronVetoSF", "PreselSF", "ElectronIdSFLoose",
                "ElectronRecoSF", "MuonIdMediumSF", "MuonIsoLooseSF_IdMedium",
                "Electron_Smearing_EGM", "MuonScaRe_PT10"]
    config = dict(
        workflow="WWgg", metaconditions="Era2022_v1",
        samplejson=str(folder / "samples.json"), taggers=[], systematics={},
        corrections={name: corr}, year={name: [era]},
        wwgg_selection=dict(z_veto="store_only", diphoton_pt_over_mass="apply",
                            jet_pt_scheme="hhbbgg_run3", sl_min_jets=0),
        wwgg_corrections=dict(jme=False, jer=False, lepton_sf=False, tau_veto="apply",
                              b_veto=mode, variation="nominal", temporary_b_veto=wp))
    cmd = [sys.executable, "-m", "higgs_dna.scripts.run_analysis",
           "--json-analysis", str(folder / "analysis.json"), "--nano-version", str(nano),
           "--executor", "iterative", "--chunk", "30000" if data else "5000"]
    if maximum is not None:
        if maximum < 1:
            raise ValueError("Use a positive --max-chunks or omit for full input")
        cmd.extend(["--max", str(maximum)])
    if not data:
        cmd.extend(["--no-trigger", "--doFlow-corrections"])
    cmd.extend(["--dump", str(folder / "parquet"), "--output", str(folder / "output.coffea"),
                "--save", str(folder / "summary.coffea")])
    return config, cmd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kind", required=True, choices=["mc", "data"])
    parser.add_argument("--era", required=True, choices=[*EARLY, "2024"])
    parser.add_argument("--nano", required=True, type=int, choices=[12, 13, 15])
    parser.add_argument("--samples", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--b-veto", choices=["off", "store_only", "apply"], default="off")
    parser.add_argument("--allow-test-wp", action="store_true")
    parser.add_argument("--max-chunks", type=int)
    parser.add_argument("--prepare-only", action="store_true")
    a = parser.parse_args()
    samples = json.loads(a.samples.read_text(encoding="utf-8-sig"))
    if not isinstance(samples, dict) or len(samples) != 1:
        parser.error("Supply one dataset per JSON file")
    name, files = next(iter(samples.items()))
    if not name.strip() or not isinstance(files, list) or not files or not all(
            isinstance(f, str) and f.strip() for f in files):
        parser.error("Expected a dataset name and a nonempty list of file paths")
    folder = a.out.resolve()
    cfg, cmd = build(a.kind, a.era, a.nano, name, folder, a.b_veto, a.allow_test_wp, a.max_chunks)
    folder.mkdir(parents=True, exist_ok=False)
    for key, value in (("analysis", cfg), ("samples", samples), ("command", cmd)):
        (folder / (key + ".json")).write_text(json.dumps(value, indent=2) + "\n")
    print("WWgg", name, a.era, "b veto", a.b_veto, folder, flush=True)
    if not a.prepare_only:
        with (folder / "run.log").open("w") as log:
            subprocess.run(cmd, cwd=ROOT, env=dict(os.environ, PYTHONPATH=str(ROOT)),
                           stdout=log, stderr=subprocess.STDOUT, check=True)


if __name__ == "__main__":
    main()
