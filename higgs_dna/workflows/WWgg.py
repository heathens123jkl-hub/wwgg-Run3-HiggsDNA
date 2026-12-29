# WWgg workflow for Run3 HiggsDNA — non-resonant HH→WWγγ preselection
# Selection conditions aligned with Analysis Note
# Based on HggSkeletonProcessor (same base as HHbbgg)

from typing import Any, Dict, List, Optional
from higgs_dna.workflows.skeleton import HggSkeletonProcessor
from higgs_dna.workflows.wwgg_features import build_features, SCHEMA_VERSION as WWGG_FEATURE_SCHEMA
from higgs_dna.selections.photon_selections import photon_preselection
from higgs_dna.selections.diphoton_selections import build_diphoton_candidates, apply_fiducial_cut_det_level
from higgs_dna.selections.wwgg_frozen_lepton_selections import select_electrons, select_muons
from higgs_dna.selections.wwgg_frozen_jet_selections import select_jets, select_jets_eta_dependent
from higgs_dna.selections.jet_selections import jetvetomap
from higgs_dna.tools.jetID import add_jetId
from higgs_dna.selections.object_selections import delta_r_mask
from higgs_dna.selections.lumi_selections import select_lumis
from higgs_dna.utils.dumping_utils import diphoton_ak_array, dump_ak_array, apply_naming_convention
from higgs_dna.tools.SC_eta import add_photon_SC_eta
from higgs_dna.tools.EELeak_region import veto_EEleak_flag
from higgs_dna.tools.EcalBadCalibCrystal_events import remove_EcalBadCalibCrystal_events
from higgs_dna.systematics import object_corrections as available_object_corrections
from higgs_dna.systematics import weight_corrections as available_weight_corrections

import awkward as ak
import numpy
import vector
import logging
import warnings
import json
import hashlib
from pathlib import Path
from coffea.analysis_tools import Weights

logger = logging.getLogger(__name__)
vector.register_awkward()


def wwgg_selection_options(options=None):
    """Apply classical_noIso before object cleaning and candidate selection."""
    result = {"z_veto": "store_only", "diphoton_pt_over_mass": "apply",
              "jet_pt_scheme": "hhbbgg_run3", "sl_min_jets": 0}
    if options is not None:
        if not isinstance(options, dict) or set(options) - set(result):
            raise ValueError("Unknown WWgg selection options")
        result.update(options)
    if result["diphoton_pt_over_mass"] != "apply":
        raise ValueError("WWgg classical_noIso requires diphoton_pt_over_mass=apply")
    if result["z_veto"] not in ("apply", "store_only"):
        raise ValueError("Invalid Z veto mode")
    if result['jet_pt_scheme'] not in ('baseline', 'hhbbgg_2024', 'hhbbgg_run3'):
        raise ValueError('Unknown WWgg jet pt scheme')
    if type(result['sl_min_jets']) is not int or result['sl_min_jets'] < 0:
        raise ValueError('WWgg sl_min_jets must be a nonnegative integer')
    return result


def wwgg_sl_category(n_lep, n_jets, minimum):
    """Use selected/cleaned jets; no MET requirement or reassignment to FH/FL."""
    return (n_lep == 1) & (n_jets >= minimum)


def wwgg_validate_corrections(names, object_registry, weight_registry):
    """Do not silently drop misspelled or duplicated production corrections."""
    if not isinstance(names, (list, tuple)) or any(not isinstance(n, str) for n in names):
        raise ValueError('WWgg corrections must be a list of names')
    if len(set(names)) != len(names):
        raise ValueError('Duplicate WWgg correction: would apply a factor twice')
    photon_calibrations = {'Scale', 'Smearing', 'Scale_Trad', 'Smearing_Trad',
                           'Scale_IJazZ', 'Smearing_IJazZ',
                           'Scale2G_IJazZ', 'Smearing2G_IJazZ'}
    if len(set(names) & photon_calibrations) > 1:
        raise ValueError('Choose exactly one nominal photon scale/smearing calibration')
    unknown = set(names) - set(object_registry) - set(weight_registry)
    if unknown:
        raise ValueError('Unknown WWgg corrections: ' + ', '.join(sorted(unknown)))


def wwgg_apply_photon_flow(processor, events, year):
    """Reuse the HHbbgg nominal flow route, only when explicitly enabled."""
    if processor.data_kind != 'mc' or not processor.doFlow_corrections:
        return events
    from higgs_dna.tools.flow_corrections import apply_flow_corrections_to_photons
    events['Photon'] = apply_flow_corrections_to_photons(
        events.Photon, events, processor.meta, year,
        processor.add_photonid_mva_run3, logger,
    )
    return events


def wwgg_select_jets(processor, jets, diphotons, muons, electrons, year):
    scheme = processor.wwgg_selection['jet_pt_scheme']
    if scheme == 'hhbbgg_run3':
        if year not in ('2022preEE','2022postEE','2023preBPix','2023postBPix','2024'):
            raise ValueError('HHbbgg Run3 jet recipe not reviewed for ' + str(year))
        processor.jet_eta_thresholds = [2.5, 3.0, 4.7]
        processor.jet_pt_thresholds = [20, 50, 20] if year == '2024' else [20, 50, 50]
        from higgs_dna.selections.jet_selections import select_jets_eta_dependent as official_select
        return official_select(processor, jets, diphotons, muons, electrons)
    if scheme == 'hhbbgg_2024':
        if year != '2024':
            raise ValueError('hhbbgg_2024 jet selection requires year=2024')
        processor.jet_eta_thresholds = [2.5, 3.0, 4.7]
        processor.jet_pt_thresholds = [20, 50, 20]
        return select_jets_eta_dependent(processor, jets, diphotons, muons, electrons)
    return select_jets(processor, jets, diphotons, muons, electrons)


def wwgg_apply_jet_veto_map(processor, events, dataset_name, year):
    """Apply the shared event-level map before constructing WWgg objects.

    Payload/interface failures must propagate. skipJetVetoMap is the only
    intentional bypass; generator normalization is computed by the caller
    before this selection.
    """
    before = len(events)
    enabled = not processor.skipJetVetoMap
    if enabled and before:
        events = jetvetomap(
            processor, events=events, logger=logger,
            dataset_name=dataset_name, year=year,
        )
    after = len(events)
    counts = {
        "cf_before_jetvetomap": before,
        "cf_after_jetvetomap": after,
        "cf_rejected_jetvetomap": before - after,
    }
    logger.info(
        "WWGG_JETVETOMAP dataset=%s year=%s enabled=%s before=%d after=%d rejected=%d",
        dataset_name, year, enabled, before, after, before - after,
    )
    return events, counts


class WWggProcessor(HggSkeletonProcessor):
    """
    HH→WWγγ non-resonant preselection processor for Run3.

    Event categories (AN Note §5.2-5.4):
      Cat 0: FH — 0 lepton + ≥4 jets  (WW→qqqq)
      Cat 1: SL — 1 lepton            (WW→qqℓν)
      Cat 2: FL — ≥2 leptons; MET, pT(γγ), mll and b-tag are stored for optimization.
    """

    def __init__(
        self,
        metaconditions: Dict[str, Any],
        systematics: Dict[str, List[Any]] = None,
        corrections: Dict[str, List[Any]] = None,
        apply_trigger: bool = False,
        nano_version: int = None,
        bTagEffFileName: Optional[str] = None,
        output_location: Optional[str] = None,
        taggers: Optional[List[Any]] = None,
        trigger_group: str = ".*DoubleEG.*",
        analysis: str = "mainAnalysis",
        applyCQR: bool = False,
        skipJetVetoMap: bool = False,
        year: Dict[str, List[str]] = None,
        fiducialCuts: str = "classical_noIso",
        doDeco: bool = False,
        Smear_sigma_m: bool = False,
        doFlow_corrections: bool = False,
        validate_with_electrons: bool = False,
        output_format: str = "parquet",
        split_mc: bool = False,
        wwgg_selection: Optional[Dict[str, Any]] = None,
        wwgg_corrections: Optional[Dict[str, Any]] = None,
    ) -> None:
        from higgs_dna.tools.wwgg_corrections import options
        self.wwgg_corrections = options(wwgg_corrections)
        self.wwgg_selection = wwgg_selection_options(wwgg_selection)
        self.wwgg_source_sha256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        self.wwgg_features_sha256 = hashlib.sha256(Path(__file__).with_name('wwgg_features.py').read_bytes()).hexdigest()
        super().__init__(
            metaconditions,
            systematics=systematics,
            corrections=corrections,
            nano_version=nano_version,
            apply_trigger=apply_trigger,
            output_location=output_location,
            bTagEffFileName=bTagEffFileName,
            taggers=taggers,
            trigger_group=trigger_group,
            analysis=analysis,
            applyCQR=applyCQR,
            skipJetVetoMap=skipJetVetoMap,
            year=year,
            fiducialCuts=fiducialCuts,
            doDeco=doDeco,
            Smear_sigma_m=Smear_sigma_m,
            doFlow_corrections=doFlow_corrections,
            validate_with_electrons=validate_with_electrons,
            output_format=output_format,
        )

        # === WW-specific overrides (after skeleton defaults are set) ===

        # WWgg uses the official classical ratios without extra isolation.
        self.fiducialCuts = "classical_noIso"

        # Photon preselection (aligned with bbgg preselection standards)
        self.min_pt_photon = 25.0
        self.min_mvaid = -0.9

        # Electron selection (AN2025_108 Table 13 tight)
        self.electron_pt_threshold = 10.0
        self.electron_max_eta = 2.5
        self.electron_photon_min_dr = 0.4
        self.electron_max_dxy = 0.05
        self.electron_max_dz = 0.1
        self.el_id_wp = "loose"   # Note Table 13: EGamma POG MVA > WP-loose

        # Muon selection (AN2025_108 Table 14 tight)
        self.muon_pt_threshold = 10.0
        self.muon_max_eta = 2.4
        self.muon_photon_min_dr = 0.4
        self.muon_max_dxy = 0.05
        self.muon_max_dz = 0.1
        self.mu_id_wp = "medium"
        self.mu_iso_wp = "loose"
        self.global_muon = True

        # AK4 Jet selection (aligned with bbgg)
        # jet_pt_threshold=20 and jet_max_eta=4.7 from skeleton defaults
        self.jet_pho_min_dr = 0.4
        self.clean_jet_pho = True
        self.clean_jet_ele = False   # bbgg: no dR(jet, e) cleaning
        self.clean_jet_muo = False   # bbgg: no dR(jet, mu) cleaning

        # Event categories
        self.categories = {0: "FH", 1: "SL", 2: "FL"}
        logger.info("WWgg selection contract: %s", self.wwgg_selection)

        logger.info("[WWggProcessor] Initialized for non-resonant HH→WWγγ")

    def postprocess(self, accumulant: Dict[Any, Any]) -> Any:
        pass

    def process(self, events):
        dataset_name = events.metadata["dataset"]
        era_entry = self.year.get(dataset_name)
        if not isinstance(era_entry, (list, tuple)) or len(era_entry) != 1:
            raise ValueError('Explicit single era required for dataset: ' + dataset_name)
        year = era_entry[0]
        from higgs_dna.tools.wwgg_official_met import ERAS
        if not isinstance(year, str) or year not in ERAS:
            raise ValueError('Unsupported era for dataset ' + dataset_name + ': ' + repr(year))
        n_total_input = len(events)  # before any selection

        # === MC/Data info ===
        self.data_kind = "mc" if hasattr(events, "GenPart") else "data"

        # === Lumi mask (data only) ===
        if self.data_kind == "data":
            # Certification errors must never silently admit uncertified Data.
            events = events[select_lumis(year, events, logger)]

        # Sum of gen weights before any event-level selection (needed for
        # normalization: weight_norm = xsec * lumi / sum_genw_presel)
        if self.data_kind == "mc":
            sum_genw_presel = numpy.sum(events.genWeight.to_numpy())
        else:
            sum_genw_presel = None

        # Read which corrections to process (same as HHbbgg)
        try:
            correction_names = self.corrections[dataset_name]
        except (KeyError, TypeError):
            correction_names = []

        wwgg_validate_corrections(correction_names, available_object_corrections,
                                  available_weight_corrections)
        if 'Scale' in correction_names and self.data_kind != 'data':
            raise ValueError('Hgg Scale is a Data correction')
        if 'Smearing' in correction_names:
            if self.data_kind != 'mc':
                raise ValueError('Hgg Smearing is an MC correction')
            if self.apply_trigger or not self.doFlow_corrections:
                raise ValueError('Updated WWgg MC requires --no-trigger --doFlow-corrections')

        from higgs_dna.tools import wwgg_official_met as official_met
        official_met.validate(year, correction_names)
        cfg = self.wwgg_corrections
        if cfg['tau_veto'] != 'apply':
            raise ValueError('WWgg requires tau_veto = apply')
        if cfg['jme'] or cfg['jer'] or cfg['lepton_sf']:
            raise ValueError('Official candidate uses registry JME and lepton SFs, not the legacy integrated backend')
        if year == '2025':
            raise ValueError('2025 full WWgg corrections pending official electron/muon SF support; no 2024 substitution')
        from higgs_dna.tools import wwgg_corrections as integrated
        enabled = cfg['jme'] or cfg['lepton_sf'] or cfg['tau_veto'] != 'off' or cfg['b_veto'] != 'off'
        from higgs_dna.tools.wwgg_smoke_wp import validate_scope
        validate_scope(year, self.nano_version, cfg['temporary_b_veto'], self.data_kind, cfg['b_veto'])
        if cfg['temporary_b_veto'] is not None:
            logger.warning('RUNTIME TEST ONLY: temporary RobustParT WP, not physics validated')
        if self.systematics and self.systematics.get(dataset_name):
            raise ValueError('WWgg does not execute the generic systematics loop; use explicit variation jobs')
        if cfg['jme'] and any('jec' in n.lower() or 'jer' in n.lower() for n in correction_names):
            raise ValueError('Do not combine WWgg V5/JRV2 with shared JME corrections')
        if cfg['lepton_sf'] and any('electron' in n.lower() and 'veto' not in n.lower() or 'muon' in n.lower() for n in correction_names):
            raise ValueError('Do not combine WWgg lepton component SFs with another lepton correction; review first')
        if cfg['jer_forward_exemption'] and self.wwgg_selection['jet_pt_scheme'] != 'hhbbgg_2024':
            raise ValueError('Forward JER exemption requires the matching eta-dependent jet cuts')
        if self.data_kind == 'data' and cfg['variation'] != 'nominal':
            raise ValueError('Variation jobs are for MC only')

        # Match the shared Run-3 event-level map, not a selected-jet mask.
        # Keep sum_genw_presel above this cut: rejected MC remains in the
        # generated-input normalization denominator.
        events, jet_veto_counts = wwgg_apply_jet_veto_map(
            self, events, dataset_name, year
        )
        early_cutflow = {
            "n_input": int(n_total_input), **jet_veto_counts,
            "n_events": 0, "cf_fh": 0, "cf_sl": 0, "cf_fl": 0,
        }
        if not len(events):
            return {"WWgg": early_cutflow}

        # === Filters & triggers ===
        events = self.apply_filters_and_triggers(events)

        # Remove events affected by EcalBadCalibCrystal (Run3 data only, same as HHbbgg L227-231)
        if self.data_kind == "data":
            excluded_years = ["2018", "2017", "2016preVFP", "2016postVFP"]
            if year not in excluded_years:
                events = remove_EcalBadCalibCrystal_events(events)

        # Photon preprocessing (same as HHbbgg L233-238):
        # zero mass/charge for vector ops, SC eta needed by scale/smearing corrections
        events["Photon"] = self.add_zero_photon_mass_and_charge(events.Photon)
        events["Photon"] = add_photon_SC_eta(events.Photon, events.PV)

        # Use HHbbgg's electron supercluster coordinates for all eras.
        electrons = events.Electron
        electrons["ScEta"] = electrons.eta + electrons.deltaEtaSC
        electrons["isScEtaEB"] = numpy.abs(electrons.ScEta) < 1.4442
        electrons["isScEtaEE"] = numpy.abs(electrons.ScEta) > 1.566
        events["Electron"] = electrons

        ee_leak_enabled = year == "2022postEE"
        if ee_leak_enabled:
            photons = veto_EEleak_flag(self, events.Photon)
            events["Photon"] = photons[photons.vetoEELeak]
            electrons = veto_EEleak_flag(self, events.Electron)
            events["Electron"] = electrons[electrons.vetoEELeak]
            logger.info("EE_LEAK %s photons_removed=%d electrons_removed=%d", year,
                        int(ak.sum(~photons.vetoEELeak)), int(ak.sum(~electrons.vetoEELeak)))

        # Save raw pT before scale/smearing corrections (same as HHbbgg L284-297)
        s_or_s_applied = False
        s_or_s_ele_applied = False
        for correction in correction_names:
            if "scale" in correction.lower() or "smearing" in correction.lower():
                if "Electron" in correction:
                    s_or_s_ele_applied = True
                else:
                    s_or_s_applied = True
        if s_or_s_applied:
            events["Photon"] = ak.with_field(events.Photon, events.Photon.pt, "pt_raw")
        if s_or_s_ele_applied:
            events["Electron"] = ak.with_field(events.Electron, events.Electron.pt, "pt_raw")

        events, nano_jets_for_met = official_met.save_nano_momenta(events)
        # === Apply object corrections (before selection, same as HHbbgg) ===
        for correction_name in correction_names:
            if correction_name == "MET_XY":
                continue
            if correction_name in available_object_corrections.keys():
                logger.info(
                    f"Applying correction {correction_name} to dataset {dataset_name}"
                )
                varying_function = available_object_corrections[correction_name]
                events = varying_function(
                    events=events, year=year
                )
            elif correction_name in available_weight_corrections:
                # event weight corrections are applied after selection
                continue
            else:
                warnings.warn(f"Could not process correction {correction_name}.")
                continue

        if cfg['jme']:
            events = integrated.apply_jme(events, cfg, self.data_kind == 'data')

        # =================================================================
        # === Photon preselection ===
        # photons passing pT > 25, |η| < 2.5, mvaID > -0.9,
        # Official HHbbgg photon preselection including electron veto.
        # =================================================================
        events = wwgg_apply_photon_flow(self, events, year)
        # Keep the same thresholds, using the NanoAOD-version-specific score name.
        if self.nano_version in (12, 13):
            for collection in ('Electron', 'Muon'):
                if 'mvaTTH' not in events[collection].fields:
                    raise ValueError(collection + '_mvaTTH missing for NanoAODv12/v13')
                events[collection] = ak.with_field(events[collection], events[collection].mvaTTH, 'promptMVA')
        photons = events.Photon
        photons = photon_preselection(self, photons, events, year=year)
        # Match upstream STXS: preselected photons, pre-cleaning e/mu/tau.
        events['PuppiMET'] = official_met.build(
            events, nano_jets_for_met, era=year, data_kind=self.data_kind,
            correction_names=correction_names,
            objects=(photons, events.Electron, events.Muon, events.Tau))
        if ak.sum(ak.num(photons) >= 2) == 0:
            return {"WWgg": early_cutflow}

        # =================================================================
        # === Diphoton candidates (classical_noIso fiducial) ===
        # =================================================================
        diphotons = build_diphoton_candidates(photons, self.min_pt_lead_photon)
        diphotons = apply_fiducial_cut_det_level(self, diphotons)
        # The official electron-validation branch skips the mass window.
        if self.validate_with_electrons:
            diphotons = diphotons[(diphotons.mass > 100) & (diphotons.mass < 180)]

        # Retain the existing output columns for the filtered candidate list.
        candidate_count = ak.num(diphotons)
        baseline_candidate_count = candidate_count
        baseline_candidate_rank = ak.where(candidate_count > 0, 0, -1)

        has_dipho = ak.num(diphotons) > 0  # baseline for all post-diphoton cutflow

        # === Build gen-level truth matching for electrons and muons (MC only) ===
        if self.data_kind == "mc":
            gen_part = events.GenPart
            gen_status1 = gen_part.status == 1
            gen_prompt = (gen_part.statusFlags & 1) > 0  # isPrompt
            # Gen prompt electrons
            gen_e_mask = gen_status1 & gen_prompt & (abs(gen_part.pdgId) == 11)
            gen_e = gen_part[gen_e_mask]
            gen_e_eta = ak.pad_none(gen_e.eta, 1)  # pad to ≥1 per event
            gen_e_phi = ak.pad_none(gen_e.phi, 1)
            # Gen prompt muons
            gen_m_mask = gen_status1 & gen_prompt & (abs(gen_part.pdgId) == 13)
            gen_m = gen_part[gen_m_mask]
            gen_m_eta = ak.pad_none(gen_m.eta, 1)
            gen_m_phi = ak.pad_none(gen_m.phi, 1)
        else:
            gen_e_eta, gen_e_phi = None, None
            gen_m_eta, gen_m_phi = None, None

        # === Electron selection: manual baseline + tight (sequential) ===
        # =================================================================
        electrons = events.Electron

        # Build reco-gen matching flag for all electrons (manual ΔR, no metric_table)
        if self.data_kind == "mc":
            reco_e_eta = electrons.eta
            reco_e_phi = electrons.phi
            # Broadcast: [N_electrons] × [N_gen_e_padded]
            deta = reco_e_eta[:, :, None] - gen_e_eta[:, None, :]
            dphi = (reco_e_phi[:, :, None] - gen_e_phi[:, None, :] + numpy.pi) % (2 * numpy.pi) - numpy.pi
            e_dr = numpy.sqrt(deta**2 + dphi**2)
            e_is_real = ak.fill_none(ak.min(e_dr, axis=-1) < 0.2, False)
        else:
            e_is_real = ak.zeros_like(electrons.pt, dtype=bool)

        # raw leading electron (before cuts, for debugging)
        electrons["dR_pho"] = delta_r_mask(electrons, diphotons.pho_lead, 0.4)
        e_conept_raw = electrons.coneept if hasattr(electrons, "coneept") else electrons.pt
        raw_ele = electrons[(e_conept_raw >= 10.0) & electrons.dR_pho]
        raw_ele = raw_ele[ak.argsort(raw_ele.pt, ascending=False)]
        first_raw_ele = ak.firsts(raw_ele)

        e_cumul = ak.ones_like(electrons.pt, dtype=bool)
        ele_cf = {}

        # === Baseline cuts (matching select_electrons exactly) ===
        e_baseline_cuts = [
            ("pt", electrons.pt > self.electron_pt_threshold),
            ("eta", abs(electrons.eta) < self.electron_max_eta),
            ("transition_veto", ~((abs(electrons.ScEta) > 1.4442) & (abs(electrons.ScEta) < 1.566))),
            ("id", electrons.cutBased >= 2),  # self.el_id_wp == "loose"
            ("dr_lead", delta_r_mask(electrons, diphotons.pho_lead, self.electron_photon_min_dr)),
            ("dr_sublead", delta_r_mask(electrons, diphotons.pho_sublead, self.electron_photon_min_dr)),
            ("dxy", abs(electrons.dxy) < self.electron_max_dxy if self.electron_max_dxy is not None else ak.ones_like(electrons.pt, dtype=bool)),
            ("dz", abs(electrons.dz) < self.electron_max_dz if self.electron_max_dz is not None else ak.ones_like(electrons.pt, dtype=bool)),
        ]
        for name, mask in e_baseline_cuts:
            e_cumul = e_cumul & mask
            e_pass_any = ak.any(e_cumul, axis=-1) & has_dipho
            e_pass_real = ak.any(e_cumul & e_is_real, axis=-1) & has_dipho
            ele_cf[f"cf_ele_base_{name}"] = int(ak.sum(e_pass_any))
            ele_cf[f"cf_ele_base_{name}_real"] = int(ak.sum(e_pass_real))
            ele_cf[f"cf_ele_base_{name}_only_fake"] = int(ak.sum(e_pass_any & ~e_pass_real))

        # Verify manual baseline matches select_electrons function
        e_cumul_original = select_electrons(self, electrons, diphotons)
        assert ak.all(e_cumul == e_cumul_original), \
            f"Manual electron baseline differs from select_electrons! Differences: {ak.sum(e_cumul != e_cumul_original)}"

        # Apply baseline
        sel_ele = electrons[e_cumul]

        # === Tight cuts (sequential on top of baseline) ===
        e_conept = sel_ele.coneept if hasattr(sel_ele, "coneept") else sel_ele.pt
        e_deltaEtaSC = sel_ele.deltaEtaSC if hasattr(sel_ele, "deltaEtaSC") else ak.zeros_like(sel_ele.eta)
        scEta = abs(sel_ele.eta + e_deltaEtaSC)
        e_cumul_tight = ak.ones_like(sel_ele.pt, dtype=bool)
        e_is_real_tight = e_is_real[e_cumul]  # gen-match for baseline-passing electrons only
        for name, mask in [
            ("conept", e_conept >= 10.0),
            ("miniIso", sel_ele.miniPFRelIso_all <= 0.4),
            ("sip3d", sel_ele.sip3d < 8),
            ("lostHits", sel_ele.lostHits == 0),
            ("convVeto", sel_ele.convVeto),
            ("hoe", sel_ele.hoe <= 0.10),
            ("eInvMinusPInv", sel_ele.eInvMinusPInv >= -0.04),
            ("promptMVA", sel_ele.promptMVA >= 0.30),
            ("sieie", ((scEta <= 1.479) & (sel_ele.sieie <= 0.011)) |
                      ((scEta > 1.479) & (sel_ele.sieie <= 0.030))),
        ]:
            e_cumul_tight = e_cumul_tight & mask
            e_pass_any = ak.any(e_cumul_tight, axis=-1) & has_dipho
            e_pass_real = ak.any(e_cumul_tight & e_is_real_tight, axis=-1) & has_dipho
            ele_cf[f"cf_ele_{name}"] = int(ak.sum(e_pass_any))
            ele_cf[f"cf_ele_{name}_real"] = int(ak.sum(e_pass_real))
            ele_cf[f"cf_ele_{name}_only_fake"] = int(ak.sum(e_pass_any & ~e_pass_real))
        sel_ele = sel_ele[e_cumul_tight]
        n_ele = ak.num(sel_ele)

        # =================================================================
        # === Muon selection: manual baseline + tight (sequential) ===
        # =================================================================
        muons = events.Muon

        # Build reco-gen matching flag for all muons (manual ΔR, no metric_table)
        if self.data_kind == "mc":
            reco_m_eta = muons.eta
            reco_m_phi = muons.phi
            deta_m = reco_m_eta[:, :, None] - gen_m_eta[:, None, :]
            dphi_m = (reco_m_phi[:, :, None] - gen_m_phi[:, None, :] + numpy.pi) % (2 * numpy.pi) - numpy.pi
            m_dr = numpy.sqrt(deta_m**2 + dphi_m**2)
            m_is_real = ak.fill_none(ak.min(m_dr, axis=-1) < 0.2, False)
        else:
            m_is_real = ak.zeros_like(muons.pt, dtype=bool)

        # raw leading muon (before cuts, for debugging)
        muons["dR_pho"] = delta_r_mask(muons, diphotons.pho_lead, 0.4)
        mu_conept_raw = muons.coneept if hasattr(muons, "coneept") else muons.pt
        raw_mu = muons[(mu_conept_raw >= 10.0) & muons.dR_pho]
        raw_mu = raw_mu[ak.argsort(raw_mu.pt, ascending=False)]
        first_raw_mu = ak.firsts(raw_mu)

        m_cumul = ak.ones_like(muons.pt, dtype=bool)
        mu_cf = {}

        # === Baseline cuts (matching select_muons exactly) ===
        m_baseline_cuts = [
            ("pt", muons.pt > self.muon_pt_threshold),
            ("eta", abs(muons.eta) < self.muon_max_eta),
            ("id", muons.mediumId),  # self.mu_id_wp == "medium"
            ("iso", muons.pfIsoId >= 2),  # self.mu_iso_wp == "loose"
            ("global", muons.isGlobal if self.global_muon else ak.ones_like(muons.pt, dtype=bool)),
            ("dr_lead", delta_r_mask(muons, diphotons.pho_lead, self.muon_photon_min_dr)),
            ("dr_sublead", delta_r_mask(muons, diphotons.pho_sublead, self.muon_photon_min_dr)),
            ("dxy", abs(muons.dxy) < self.muon_max_dxy if self.muon_max_dxy is not None else ak.ones_like(muons.pt, dtype=bool)),
            ("dz", abs(muons.dz) < self.muon_max_dz if self.muon_max_dz is not None else ak.ones_like(muons.pt, dtype=bool)),
        ]
        for name, mask in m_baseline_cuts:
            m_cumul = m_cumul & mask
            m_pass_any = ak.any(m_cumul, axis=-1) & has_dipho
            m_pass_real = ak.any(m_cumul & m_is_real, axis=-1) & has_dipho
            mu_cf[f"cf_mu_base_{name}"] = int(ak.sum(m_pass_any))
            mu_cf[f"cf_mu_base_{name}_real"] = int(ak.sum(m_pass_real))
            mu_cf[f"cf_mu_base_{name}_only_fake"] = int(ak.sum(m_pass_any & ~m_pass_real))

        # Verify manual baseline matches select_muons function
        m_cumul_original = select_muons(self, muons, diphotons)
        assert ak.all(m_cumul == m_cumul_original), \
            f"Manual muon baseline differs from select_muons! Differences: {ak.sum(m_cumul != m_cumul_original)}"

        # Apply baseline
        sel_mu = muons[m_cumul]

        # === Tight cuts (sequential on top of baseline) ===
        mu_conept = sel_mu.coneept if hasattr(sel_mu, "coneept") else sel_mu.pt
        m_cumul_tight = ak.ones_like(sel_mu.pt, dtype=bool)
        m_is_real_tight = m_is_real[m_cumul]  # gen-match for baseline-passing muons only
        for name, mask in [
            ("conept", mu_conept >= 10.0),
            ("miniIso", sel_mu.miniPFRelIso_all <= 0.4),
            ("sip3d", sel_mu.sip3d < 8),
            ("promptMVA", sel_mu.promptMVA >= 0.5),
        ]:
            m_cumul_tight = m_cumul_tight & mask
            m_pass_any = ak.any(m_cumul_tight, axis=-1) & has_dipho
            m_pass_real = ak.any(m_cumul_tight & m_is_real_tight, axis=-1) & has_dipho
            mu_cf[f"cf_mu_{name}"] = int(ak.sum(m_pass_any))
            mu_cf[f"cf_mu_{name}_real"] = int(ak.sum(m_pass_real))
            mu_cf[f"cf_mu_{name}_only_fake"] = int(ak.sum(m_pass_any & ~m_pass_real))
        sel_mu = sel_mu[m_cumul_tight]
        n_mu = ak.num(sel_mu)

        # === Combined lepton multiplicity ===
        n_lep = n_ele + n_mu

        # =================================================================
        # === AK4 Jet selection ===
        # pT > 20, |η| < 4.7, tightLepVeto, dR cleaning vs photon only
        # =================================================================
        jets = events.Jet
        jets["jetId"] = integrated.jet_id(jets) if cfg['jme'] else add_jetId(jets, self.nano_version, year)
        jets_clean = wwgg_select_jets(self, jets, diphotons, sel_mu, sel_ele, year)
        sel_jets = jets[jets_clean]

        n_jets = ak.num(sel_jets)

        # =================================================================
        # === Z-veto: |m(e± + γ_lead) - 91.2| > 5 GeV ===
        # =================================================================
        Z_veto = ak.ones_like(n_jets, dtype=bool)
        has_ele = n_ele > 0
        if ak.any(has_ele):
            first_ele = ak.firsts(sel_ele)
            lead_pho = ak.firsts(diphotons.pho_lead)
            e_4p = ak.zip({"pt": first_ele.pt, "eta": first_ele.eta,
                           "phi": first_ele.phi, "mass": first_ele.mass},
                          with_name="Momentum4D")
            pho_4p = ak.zip({"pt": lead_pho.pt, "eta": lead_pho.eta,
                            "phi": lead_pho.phi, "mass": lead_pho.mass},
                           with_name="Momentum4D")
            megamma = (e_4p + pho_4p).mass
            Z_veto = ak.where(has_ele, abs(megamma - 91.2) > 5, Z_veto)

        # =================================================================
        # === Photon ID ===
        # =================================================================
        pho_id = (ak.firsts(diphotons.pho_lead.mvaID) > -0.7) & \
                 (ak.firsts(diphotons.pho_sublead.mvaID) > -0.7)

        # =================================================================
        # === Event categorization (from AN Note §5.2-5.4) ===
        #   Cat 0: FH — 0 lepton + ≥4 jets  (WW→qqqq)
        #   Cat 1: SL — 1 lepton + configured minimum selected jets (default 0)
        #   Cat 2: FL — >=2 leptons (FL-specific cuts saved as output, not applied here)
        # =================================================================
        cat = -1 * ak.ones_like(n_jets, dtype=numpy.int32)  # -1 = unassigned

        # Cat 0: FH = 0 lepton + >=4 jets
        cat_fh = (n_lep == 0) & (n_jets >= 4)
        cat = ak.where(cat_fh, 0, cat)

        # Cat 1: SL = 1 lepton + no minimum jet count by default; no MET cut.
        cat_sl = wwgg_sl_category(n_lep, n_jets, self.wwgg_selection['sl_min_jets'])
        cat = ak.where(cat_sl, 1, cat)

        # Cat 2: FL = >=2 leptons (tight cuts applied)
        # FL-specific cuts (MET, pT(gg), Zll veto, ...) are NOT applied here;
        # they are saved as output variables for later optimization.
        cat_fl_base = (n_lep >= 2) & has_dipho
        cat_fl = cat_fl_base
        fl_cf = {}

        # Compute FL diagnostic variables for output (not used as cuts)
        # Always define these branches, including chunks without FL events.
        fl_out = {
            "fl_met_pt": events.PuppiMET.pt,
            "fl_dipho_pt": ak.fill_none(ak.firsts(diphotons.pt), -999),
            "fl_diagnostics_valid": ak.fill_none(cat_fl_base, False),
        }
        for key in ("fl_mll", "fl_lead_lep_pt", "fl_sublead_lep_pt", "fl_drll"):
            fl_out[key] = ak.ones_like(n_lep, dtype=numpy.float64) * -999
        fl_out["fl_has_btag"] = ak.zeros_like(n_lep, dtype=bool)
        if ak.any(cat_fl_base):
            all_lep = ak.concatenate([sel_ele, sel_mu], axis=1)
            all_lep = all_lep[ak.argsort(all_lep.pt, ascending=False)]
            lead_lep = ak.firsts(all_lep)
            sublead_lep = ak.firsts(all_lep[..., 1:])
            lead_4v = ak.zip({"pt": lead_lep.pt, "eta": lead_lep.eta,
                              "phi": lead_lep.phi, "mass": lead_lep.mass},
                             with_name="Momentum4D")
            sublead_4v = ak.zip({"pt": sublead_lep.pt, "eta": sublead_lep.eta,
                                 "phi": sublead_lep.phi, "mass": sublead_lep.mass},
                                with_name="Momentum4D")

            btag_medium_wp = {"2022preEE": 0.3040, "2022postEE": 0.3040,
                              "2023preBPix": 0.3040, "2023postBPix": 0.3040}
            btag_cut = btag_medium_wp.get(year, 0.3040)

            fl_out["fl_met_pt"] = events.PuppiMET.pt
            fl_out["fl_dipho_pt"] = ak.fill_none(ak.firsts(diphotons.pt), -999)
            fl_out["fl_mll"] = ak.fill_none((lead_lep + sublead_lep).mass, -999)
            fl_out["fl_lead_lep_pt"] = ak.fill_none(lead_lep.pt, -999)
            fl_out["fl_sublead_lep_pt"] = ak.fill_none(sublead_lep.pt, -999)
            fl_out["fl_drll"] = ak.fill_none(lead_4v.deltaR(sublead_4v), -999)
            fl_out["fl_has_btag"] = ak.fill_none(ak.any(sel_jets.btagDeepFlavB > btag_cut, axis=-1), False)

        cat = ak.where(cat_fl, 2, cat)

        # =================================================================
        # === Final preselection ===
        # =================================================================
        Z_veto_applied = Z_veto if self.wwgg_selection["z_veto"] == "apply" else ak.ones_like(n_jets, dtype=bool)
        presel = pho_id & Z_veto_applied & (cat >= 0)
        before_veto = ak.fill_none(presel & ~ak.is_none(ak.firsts(diphotons)), False)
        veto = integrated.veto_flags(events, ak.firsts(diphotons), sel_ele, sel_mu, sel_jets, cfg,
                                     b_validation_mask=before_veto)
        veto_counts = {'cf_before_analysis_veto': int(ak.sum(before_veto)),
                       'cf_tau_rejected_alone': int(ak.sum(before_veto & veto['tau_veto'])),
                       'cf_b_rejected_alone': int(ak.sum(before_veto & veto['b_veto'])),
                       'cf_both_veto_overlap': int(ak.sum(before_veto & veto['tau_veto'] & veto['b_veto']))}
        if cfg['tau_veto'] == 'apply': presel = presel & ~veto['tau_veto']
        b_efficiency_record = None
        if cfg['b_efficiency'] and self.data_kind == 'mc':
            from higgs_dna.tools.wwgg_b_efficiency import collect
            # Evaluate on the same pre-b-veto candidates, after the configured
            # tau veto. Never estimate efficiency from the surviving b-veto rows.
            efficiency_mask = ak.fill_none(presel & ~ak.is_none(ak.firsts(diphotons)), False)
            b_efficiency_record = collect(sel_jets[efficiency_mask],
                events.genWeight[efficiency_mask], cat[efficiency_mask])
        presel = integrated.apply_b_veto(presel, veto, cfg)
        veto_counts['cf_after_analysis_veto'] = int(ak.sum(ak.fill_none(presel,False)))

        # drop events without a preselected diphoton candidate (same as HHbbgg L1550)
        sel_none = ~ak.is_none(ak.firsts(diphotons))
        # Option-bool slicing preserves None as an empty output slot.
        # Only explicit True decisions represent selected events.
        mask = ak.fill_none(presel & sel_none, False)
        diphotons = diphotons[mask]

        # =================================================================
        # === Dump output ===
        # =================================================================
        first_diphoton = ak.firsts(diphotons)
        cat_mask = cat[mask]

        if self.output_location is not None:
            akarr = diphoton_ak_array(self, first_diphoton)

            for key, values in veto.items():
                akarr[key] = values[mask]
            akarr['tau_veto_applied'] = ak.ones_like(cat_mask,dtype=bool) & (cfg['tau_veto']=='apply')
            akarr['b_veto_applied'] = ak.ones_like(cat_mask,dtype=bool) & (cfg['b_veto']=='apply')
            akarr["n_ele"] = n_ele[mask]
            akarr["n_mu"] = n_mu[mask]
            akarr["n_lep"] = n_lep[mask]
            akarr["n_jets"] = n_jets[mask]
            akarr["pass_sl_njet_requirement"] = n_jets[mask] >= self.wwgg_selection['sl_min_jets']
            akarr["category"] = cat_mask
            for key in ("run", "luminosityBlock", "event"):
                akarr[key] = events[key][mask]
            akarr["pass_zveto_baseline"] = ak.fill_none(Z_veto[mask], False)
            akarr["pass_photon_id_m07"] = (first_diphoton.pho_lead.mvaID > -0.7) & (first_diphoton.pho_sublead.mvaID > -0.7)
            akarr["pass_lead_ratio_baseline"] = first_diphoton.pho_lead.pt / first_diphoton.mass > 1 / 3
            akarr["pass_sublead_ratio_baseline"] = first_diphoton.pho_sublead.pt / first_diphoton.mass > 1 / 4
            akarr["pass_baseline_on_stored_candidate"] = (
                akarr["pass_zveto_baseline"] & akarr["pass_lead_ratio_baseline"]
                & akarr["pass_sublead_ratio_baseline"])
            akarr["zveto_applied"] = ak.ones_like(cat_mask, dtype=bool) & (self.wwgg_selection["z_veto"] == "apply")
            akarr["pt_over_mass_applied"] = ak.ones_like(cat_mask, dtype=bool) & (self.wwgg_selection["diphoton_pt_over_mass"] == "apply")
            akarr["n_diphoton_candidates"] = candidate_count[mask]
            akarr["n_baseline_diphoton_candidates"] = baseline_candidate_count[mask]
            akarr["baseline_candidate_rank"] = baseline_candidate_rank[mask]
            akarr["candidate_collection_matches_baseline"] = candidate_count[mask] == baseline_candidate_count[mask]

            # === Event weights (same architecture as HHbbgg) ===
            if self.data_kind == "mc":
                event_weights = Weights(size=len(events[mask]), storeIndividual=True)
                event_weights._weight = ak.to_numpy(events.genWeight[mask])

                # Weight corrections (SFs) applied after selection
                for correction_name in correction_names:
                    if correction_name in available_weight_corrections:
                        logger.info(
                            f"Adding correction {correction_name} to weight collection of dataset {dataset_name}"
                        )
                        varying_function = available_weight_corrections[correction_name]
                        event_weights = varying_function(
                            events=events[mask],
                            photons=first_diphoton,
                            muons=sel_mu[mask],
                            electrons=sel_ele[mask],
                            jets=sel_jets[mask],
                            weights=event_weights,
                            dataset_name=dataset_name,
                            year=year,
                            bTagEffFileName="WWgg",
                        )

                if cfg['lepton_sf']:
                    sf_diagnostics = {}
                    components = integrated.lepton_components(sel_ele[mask],sel_mu[mask],diagnostics=sf_diagnostics)
                    for name, value in sf_diagnostics.items(): akarr[name] = value
                    for name in ('mu_id','mu_iso','electron_id','electron_reco'):
                        direction = cfg['variation'][len(name)+1:] if cfg['variation'].startswith(name+'_') else 'nominal'
                        event_weights.add('wwgg_'+name, components[name+'_'+direction])
                    for name, value in components.items(): akarr['sf_'+name] = value
                # Persist each actual nominal factor for later attribution.
                for name, value in event_weights._weights.items():
                    akarr['sf_component_'+name] = value
                weight_arr = ak.Array(event_weights.weight())
                akarr["weight"] = weight_arr
                central = numpy.ones(len(weight_arr))
                for value in event_weights._weights.values(): central *= value
                akarr["weight_central"] = central
            else:
                akarr["weight"] = ak.ones_like(first_diphoton.pt)
                akarr["weight_central"] = ak.ones_like(first_diphoton.pt)

            # FL output variables (for post-hoc cut optimization)
            for k, v in fl_out.items():
                akarr[k] = ak.fill_none(v[mask], -999)

            # ---- raw leading lepton (pre-cut, for debugging) ----
            first_raw_ele_m = ak.firsts(raw_ele[mask])
            first_raw_mu_m = ak.firsts(raw_mu[mask])
            for var in ["pt", "eta", "phi", "dxy", "dz", "mvaIso_WP80", "mvaIso_WP90", "cutBased"]:
                if hasattr(first_raw_ele_m, var):
                    akarr[f"raw_ele_{var}"] = ak.fill_none(getattr(first_raw_ele_m, var), -999)
            for var in ["pt", "eta", "phi", "dxy", "dz", "tightId", "pfIsoId", "isGlobal"]:
                if hasattr(first_raw_mu_m, var):
                    akarr[f"raw_mu_{var}"] = ak.fill_none(getattr(first_raw_mu_m, var), -999)

            # ---- leading electron (for cut validation) ----
            ele_masked = sel_ele[mask]
            first_ele = ak.firsts(ele_masked)
            for var in ["pt", "eta", "phi", "mass", "dxy", "dz",
                        "mvaIso_WP80", "mvaIso_WP90", "cutBased",
                        "pfRelIso03_all", "mvaIso"]:
                if hasattr(first_ele, var):
                    akarr[f"lead_ele_{var}"] = ak.fill_none(getattr(first_ele, var), -999)

            # ---- leading muon (for cut validation) ----
            mu_masked = sel_mu[mask]
            first_mu = ak.firsts(mu_masked)
            for var in ["pt", "eta", "phi", "mass", "dxy", "dz",
                        "tightId", "mediumId", "looseId",
                        "pfIsoId", "isGlobal", "pfRelIso04_all",
                        "tunepRelPt"]:
                if hasattr(first_mu, var):
                    akarr[f"lead_mu_{var}"] = ak.fill_none(getattr(first_mu, var), -999)

            # ---- Z-veto variable ----
            Z_megamma = ak.ones_like(first_diphoton.pt) * -999
            has_ele_mask = ak.fill_none(n_ele[mask] > 0, False)
            if ak.any(has_ele_mask):
                ele_4v = ak.zip({"pt": first_ele.pt, "eta": first_ele.eta,
                                 "phi": first_ele.phi, "mass": first_ele.mass},
                                with_name="Momentum4D")
                pho_4v = ak.zip({"pt": first_diphoton.pho_lead.pt,
                                 "eta": first_diphoton.pho_lead.eta,
                                 "phi": first_diphoton.pho_lead.phi,
                                 "mass": first_diphoton.pho_lead.mass},
                                with_name="Momentum4D")
                Z_megamma = ak.fill_none(ak.where(has_ele_mask, (ele_4v + pho_4v).mass, -999), -999)
            akarr["Z_megamma"] = Z_megamma

            # Output-only variables built from the very same candidate and objects.
            # No cut or weight calculation is delegated to this helper.
            features = build_features(events[mask], first_diphoton, sel_ele[mask],
                                      sel_mu[mask], sel_jets[mask], self.data_kind == 'mc')
            for key, value in features.items():
                if key in akarr.fields:
                    raise RuntimeError('Duplicate WWgg output column: '+key)
                akarr[key] = value
            source_file = str(events.metadata.get('filename', ''))
            source_id = int(hashlib.sha256(source_file.encode()).hexdigest()[:16], 16)
            akarr['audit_source_file_id'] = numpy.full(len(akarr), source_id, dtype=numpy.uint64)

            akarr = akarr[
                [field for field in akarr.fields if "lead_fixedGridRhoAll" not in field]
            ]

            fname = apply_naming_convention(self, events)
            metadata = {
                "wwgg_selection": json.dumps(self.wwgg_selection, sort_keys=True),
                "wwgg_source_sha256": self.wwgg_source_sha256,
                "wwgg_selection_schema": "7",
                "wwgg_photon_ee_leak_veto": json.dumps(ee_leak_enabled),
                "wwgg_electron_ee_leak_veto": json.dumps(ee_leak_enabled),
                "wwgg_fiducial_definition": "classical_noIso",
                "wwgg_final_photon_id_min": "-0.7",
                "wwgg_final_photon_id_operator": ">",
                "wwgg_diphoton_fiducial": self.fiducialCuts,
                "wwgg_feature_schema": WWGG_FEATURE_SCHEMA,
                "wwgg_features_sha256": self.wwgg_features_sha256,
                "wwgg_dataset": dataset_name,
                "wwgg_era": str(year),
                "wwgg_runtime_test_only": "true",
                "wwgg_b_veto_mode": cfg["b_veto"],
                "wwgg_temporary_b_wp": json.dumps(cfg["temporary_b_veto"],sort_keys=True),
                "wwgg_source_file": source_file,
                "wwgg_source_file_id": str(source_id),
                "wwgg_corrections": json.dumps(correction_names),
                "wwgg_integrated_config": json.dumps(cfg,sort_keys=True),
                "wwgg_integrated_payloads": json.dumps({"backend": "official_registry", "reference_commit": official_met.UPSTREAM_COMMIT},sort_keys=True),
                "wwgg_analysis_veto_counts": json.dumps(veto_counts,sort_keys=True),
                "wwgg_jer_met_propagation": json.dumps(self.data_kind == "mc" and "pt_jer" in events.Jet.fields),
                "wwgg_met_xy": json.dumps("MET_XY" in correction_names),
                "wwgg_pending_efficiency_SFs": "tau-veto,b-veto,extra-promptMVA/miniIso",
                "wwgg_flow_precision": "official_default" if self.doFlow_corrections else "disabled",
                "wwgg_photon_flow_enabled": json.dumps(self.data_kind == 'mc' and self.doFlow_corrections),
                "wwgg_jet_pt_scheme": self.wwgg_selection['jet_pt_scheme'],
                "wwgg_jet_pt_thresholds": json.dumps(getattr(self,"jet_pt_thresholds",None)),
                "wwgg_jet_eta_thresholds": json.dumps(getattr(self,"jet_eta_thresholds",None)),
                "wwgg_jetvetomap_enabled": json.dumps(not self.skipJetVetoMap),
                "wwgg_jetvetomap_interface": "event_level_v1",
                "wwgg_jetvetomap_counts": json.dumps(jet_veto_counts, sort_keys=True),
            }
            if self.data_kind == "mc":
                metadata["sum_genw_presel"] = str(sum_genw_presel)
                metadata["sum_weight_central"] = str(
                    ak.sum(event_weights.weight())
                )
            else:
                metadata["sum_genw_presel"] = "Data"
            # Store weighted pass/fail accounting on the saved candidate, not
            # a claim of exact baseline replay when the candidate list changes.
            for flag in ("pass_zveto_baseline", "pass_lead_ratio_baseline",
                         "pass_sublead_ratio_baseline", "pass_baseline_on_stored_candidate"):
                for state in (True, False):
                    weights = akarr["weight"][akarr[flag] == state]
                    prefix = flag + ("_pass" if state else "_fail")
                    metadata[prefix + "_rows"] = str(len(weights))
                    metadata[prefix + "_sumw"] = str(float(ak.sum(weights)))
                    metadata[prefix + "_sumw2"] = str(float(ak.sum(weights * weights)))
            if b_efficiency_record is not None:
                b_efficiency_record['dataset'] = dataset_name
                b_efficiency_record['source_file'] = source_file
                b_efficiency_record['partition_output'] = fname
                b_efficiency_record['variation'] = cfg['variation']
                b_efficiency_record['selection'] = self.wwgg_selection
                b_efficiency_record['diphoton_fiducial'] = self.fiducialCuts
                b_efficiency_record['corrections'] = cfg
                metadata['wwgg_b_efficiency'] = json.dumps(b_efficiency_record, allow_nan=False)
            subdirs = []
            if "dataset" in events.metadata:
                subdirs.append(events.metadata["dataset"])
            subdirs.append(cfg["variation"])

            dump_ak_array(self, ak.to_packed(akarr), fname, self.output_location, metadata, subdirs)

        return {
            "WWgg": {
                "n_input": int(n_total_input),
                **jet_veto_counts,
                "cf_2photon": int(ak.sum(ak.num(photons) >= 2)),
                "cf_diphoton": int(ak.sum(has_dipho)),
                **ele_cf,
                **mu_cf,
                **fl_cf,
                "cf_jet_raw": int(ak.sum((ak.num(sel_jets) > 0) & has_dipho)),
                "cf_haslep": int(ak.sum((n_lep > 0) & has_dipho)),
                "cf_zveto": int(ak.sum(Z_veto & has_dipho)),
                "cf_phoid": int(ak.sum(pho_id & has_dipho)),
                "cf_fl_base": int(ak.sum(cat_fl_base)),
                **veto_counts,
                "n_events": int(ak.sum(mask)),
                "cf_fh": int(ak.sum(cat_mask == 0)),
                "cf_sl": int(ak.sum(cat_mask == 1)),
                "cf_fl": int(ak.sum(cat_mask == 2)),
            }
        }
