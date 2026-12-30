import gzip
import json
import unittest
from pathlib import Path
from unittest.mock import patch

import awkward as ak

from run_wwgg import build, EARLY, temporary_config
from higgs_dna.tools.wwgg_corrections import options, veto_flags, apply_b_veto


class TestWWgg(unittest.TestCase):
    def test_btag_download_location(self):
        from higgs_dna.tools.wwgg_b_veto import load_b_config
        expected = Path("repo/higgs_dna/systematics/JSONs/bTagSF/2024_Summer24/btagging.json.gz")
        node = dict(nodetype="category", input="working_point", content=[dict(key="T", value=0.4648)])
        doc = dict(corrections=[dict(name="UParTAK4_wp_values", data=node)])
        with patch.object(Path, "is_file", autospec=True, side_effect=lambda p: p == expected), patch.object(
                Path, "read_bytes", return_value=gzip.compress(json.dumps(doc).encode())):
            cfg = load_b_config("repo")
        self.assertEqual(Path(cfg["payload"]), expected)
        self.assertEqual(cfg["threshold"], 0.4648)

    def test_matrix(self):
        for era in [*EARLY, "2024"]:
            for kind in ["data", "mc"]:
                for nano in [12, 13, 15]:
                    args = (kind, era, nano, "test", Path("out"))
                    valid = nano == 15 if era == "2024" else nano == 12 or (kind == "mc" and nano == 13)
                    if not valid:
                        with self.assertRaises(ValueError):
                            build(*args)
                        continue
                    cfg, cmd = build(*args)
                    c = options(cfg["wwgg_corrections"])
                    self.assertEqual((c["tau_veto"], c["b_veto"]), ("apply", "off"))
                    self.assertIsNone(c["temporary_b_veto"])
                    self.assertEqual("--no-trigger" in cmd, kind == "mc")
                    self.assertIn("MuonScaRe_PT10", cfg["corrections"]["test"])
                    for mode in ("store_only", "apply"):
                        if era in EARLY:
                            with self.assertRaises(ValueError):
                                build(*args, mode)
                        conf, _ = build(*args, mode, True)
                        self.assertEqual(conf["wwgg_corrections"]["b_veto"], mode)
        with self.assertRaises(ValueError):
            build("mc", "2025", 15, "test", Path("out"))

    def test_veto(self):
        events = ak.Array([{"event": i, "Tau": []} for i in range(3)])
        jets = ak.Array([[dict(pt=40., eta=1., btagRobustParTAK4B=x)] for x in (.5, .1, .9)])
        tau = dict(tau_trial_n_invalid=ak.Array([0, 0, 0]), tau_trial_veto=ak.Array([False, False, True]))
        for mode in ("off", "store_only", "apply"):
            cfg = options(dict(b_veto=mode, temporary_b_veto=temporary_config()))
            with patch("higgs_dna.tools.wwgg_tau_veto.evaluate", return_value=tau), patch(
                    "higgs_dna.tools.wwgg_b_veto.load_b_config", side_effect=AssertionError):
                flags = veto_flags(events, None, None, None, None if mode == "off" else jets, cfg)
            self.assertEqual(flags["b_veto"].to_list(), [mode != "off", False, mode != "off"])
            mask = apply_b_veto(~flags["tau_veto"], flags, cfg)
            self.assertEqual(mask.to_list(), [mode != "apply", True, False])
        with self.assertRaises(ValueError):
            options(dict(b_veto="off", b_efficiency=True))
        with self.assertRaises(ValueError):
            options(dict(b_veto="invalid"))
