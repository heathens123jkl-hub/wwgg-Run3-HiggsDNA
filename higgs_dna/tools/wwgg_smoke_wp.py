"""Explicit temporary discriminator choice, never an official working point."""
import math

EARLY = {'2022preEE': 12, '2022postEE': 12, '2023preBPix': 13, '2023postBPix': 13}

def temporary_config():
    return dict(branch='btagRobustParTAK4B', threshold=0.5, pt_min=30.,
                abs_eta_max=2.5, purpose='runtime_test_only', wp='UNVALIDATED_PLACEHOLDER')

def validate_temporary(cfg):
    if not isinstance(cfg, dict) or set(cfg) != set(temporary_config()):
        raise ValueError('Explicit temporary WP schema required')
    for key in ('branch','pt_min','abs_eta_max','purpose','wp'):
        if cfg[key] != temporary_config()[key]:
            raise ValueError('Unsupported temporary WP setting: '+key)
    if isinstance(cfg['threshold'], bool) or not isinstance(cfg['threshold'], (int,float)) or not math.isfinite(cfg['threshold']) or not 0 < cfg['threshold'] < 1:
        raise ValueError('Temporary threshold must be finite and between zero and one')

def validate_scope(year, nano_version, cfg, data_kind='mc', b_veto='apply'):
    if data_kind not in ('data', 'mc') or b_veto not in ('off', 'store_only', 'apply'):
        raise ValueError('Invalid sample kind or b veto mode')
    allowed = (12,) if data_kind == 'data' else (12, 13)
    if year in EARLY and nano_version in allowed:
        if b_veto != 'off':
            validate_temporary(cfg)
        return
    if year == '2024' and nano_version == 15 and cfg is None:
        return
    raise ValueError('Unsupported era/NanoAOD combination or unexpected temporary WP')
