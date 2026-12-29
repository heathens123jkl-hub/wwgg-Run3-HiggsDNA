"""Thin WWgg adapter to the pinned official HiggsDNA Type-1/XY MET APIs.

No calibration formulas or payload substitutions are implemented here.
Use in an official HiggsDNA checkout, not the old production environment.
"""
ERAS = ('2022preEE', '2022postEE', '2023preBPix', '2023postBPix', '2024', '2025')
UPSTREAM_COMMIT = '8c6273a1df6b55888756472755ca5931a66a3c52'


def validate(era, names):
    if era not in ERAS:
        raise ValueError(f'Use an explicit supported era: {ERAS}; got {era}')
    if era == '2025' and 'MET_XY' in names:
        raise ValueError('Pinned upstream has no 2025 MET XY payload dispatch')
    jme = [n for n in names if n.startswith(('jec_', 'jerc_')) and 'fatjet' not in n and 'AK8' not in n]
    if len(jme) != 1:
        raise ValueError('Official Type-1 MET requires exactly one explicit AK4 JEC/JERC correction')


def save_nano_momenta(events):
    import awkward as ak
    original_jets = events.Jet
    for name in ('Photon', 'Electron', 'Muon', 'Tau', 'Jet'):
        obj = events[name]
        events[name] = ak.with_field(obj, obj.pt, 'pt_nano')
    return events, original_jets


def build(events, nano_jets, *, era, data_kind, correction_names,
          objects, variation='nominal', systematic_names=()):
    validate(era, correction_names)
    from higgs_dna.systematics.MET_systematics import (
        build_type1_puppimet, build_puppimet_variations,
        propagate_object_corrections_to_met,
    )
    from higgs_dna.utils.dumping_utils import get_obj_syst_dict
    jet_systematics, jets_dct = get_obj_syst_dict(events.Jet, ['pt', 'mass'])
    type1, factory_names = build_type1_puppimet(
        events=events, corrected_jets=events.Jet, nano_jets=nano_jets,
        jets_dct=jets_dct, jet_systematics=jet_systematics,
        year=era, data_kind=data_kind, correction_names=correction_names,
    )
    variations = build_puppimet_variations(
        type1, events=events, year=era, data_kind=data_kind,
        factory_names=factory_names, nano_met_variations={'nominal': events.PuppiMET},
        correction_names=correction_names, systematic_names=systematic_names,
    )
    if variation not in variations:
        raise ValueError(f'MET variation not built: {variation}')
    return propagate_object_corrections_to_met(variations[variation], objects=objects, raw_pt_name='pt_nano')
