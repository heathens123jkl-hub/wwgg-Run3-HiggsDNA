"""Streaming event cuts on WWgg Parquet outputs; never renormalize weights.

Run directly with Python (only numpy and pyarrow are required).
Input ROOT/NanoAOD objects are not reselected and candidate ordering is frozen.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq


def cut_masks(table, config):
    def col(name):
        if name not in table.column_names:
            raise ValueError(f"Required column missing: {name}")
        if table[name].null_count:
            raise ValueError(f"Null selection values: {name}")
        value = table[name].to_numpy(zero_copy_only=False)
        if not np.isfinite(value).all():
            raise ValueError(f"Nonfinite selection values: {name}")
        return value

    masks = []
    if config['channel'] != 'all':
        masks.append(('channel', col('category') == {'FH': 0, 'SL': 1, 'FL': 2}[config['channel']]))
    if config['z_veto']:
        masks.append(('z_veto', col('pass_zveto_baseline') == True))
    if config['sl_min_jets'] is not None:
        masks.append(('sl_min_jets', (col('category') != 1) | (col('n_jets') >= config['sl_min_jets'])))
    if config['photon_id_min'] is not None:
        masks.append(('photon_id', (col('lead_mvaID') > config['photon_id_min']) &
                      (col('sublead_mvaID') > config['photon_id_min'])))
    if config['pt_over_mass']:
        masks.append(('pt_over_mass', (col('pass_lead_ratio_baseline') == True) &
                      (col('pass_sublead_ratio_baseline') == True)))
    for veto in ('tau', 'b'):
        if config[veto + '_veto']:
            masks.append((veto + '_veto', col(veto + '_veto') == False))
    return masks


def accounting(weights, mask):
    w = weights[mask]
    return dict(rows=int(mask.sum()), sumw=float(w.sum()), sumw2=float(np.square(w).sum()),
                sum_absw=float(np.abs(w).sum()), negative_weights=int((w < 0).sum()))


def select_file(source, target, config, batch_size=100000):
    if target.exists():
        raise FileExistsError(target)
    pf = pq.ParquetFile(source)
    metadata = dict(pf.schema_arrow.metadata or {})
    # Never pretend an uncomputed veto flag (legacy default False) is a measurement.
    for veto in ('tau', 'b'):
        if config[veto + '_veto']:
            upstream = json.loads(metadata.get(b'wwgg_integrated_config', b'{}'))
            if upstream.get(veto + '_veto', 'off') == 'off':
                raise ValueError(f"{veto} veto was not evaluated in {source}")
    if b'wwgg_postselection' in metadata:
        raise ValueError(f"Already postselected: {source}; use the original input")
    metadata[b'wwgg_postselection'] = json.dumps(config, sort_keys=True).encode()
    metadata[b'wwgg_postselection_source'] = str(source.resolve()).encode()
    metadata[b'wwgg_postselection_normalization'] = b'Original preselection denominator preserved; weights unchanged'
    schema = pf.schema_arrow.with_metadata(metadata)
    stages = {}
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix('.parquet.partial')
    if temporary.exists():
        raise FileExistsError(temporary)
    try:
        with pq.ParquetWriter(temporary, schema, compression='zstd') as writer:
            for batch in pf.iter_batches(batch_size=batch_size):
                table = pa.Table.from_batches([batch])
                weight_name = config['weight_column']
                if weight_name not in table.column_names or table[weight_name].null_count:
                    raise ValueError(f"Missing/null weight column: {weight_name}")
                weights = table[weight_name].to_numpy(zero_copy_only=False).astype(float)
                if not np.isfinite(weights).all():
                    raise ValueError('Nonfinite weights')
                mask = np.ones(len(table), dtype=bool)
                for name, decision in [('input', mask.copy()), *cut_masks(table, config)]:
                    mask &= decision
                    values = accounting(weights, mask)
                    entry = stages.setdefault(name, {key: 0 for key in values})
                    for key, value in values.items():
                        entry[key] += value
                writer.write_table(table.filter(pa.array(mask)).replace_schema_metadata(metadata))
        temporary.rename(target)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    return dict(source=str(source), output=str(target), stages=stages,
                source_rows=pf.metadata.num_rows,
                original_sum_genw_presel=metadata.get(b'sum_genw_presel', b'not recorded').decode())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--channel', choices=['all', 'FH', 'SL', 'FL'], default='all')
    parser.add_argument('--z-veto', action='store_true')
    parser.add_argument('--sl-min-jets', type=int)
    parser.add_argument('--photon-id-min', type=float)
    parser.add_argument('--pt-over-mass', action='store_true')
    parser.add_argument('--tau-veto', action='store_true')
    parser.add_argument('--b-veto', action='store_true')
    parser.add_argument('--weight-column', default='weight')
    parser.add_argument('--batch-size', type=int, default=100000)
    args = parser.parse_args()
    if args.sl_min_jets is not None and args.sl_min_jets < 0:
        parser.error('--sl-min-jets must be nonnegative')
    if args.photon_id_min is not None and not np.isfinite(args.photon_id_min):
        parser.error('--photon-id-min must be finite')
    if args.batch_size < 1:
        parser.error('--batch-size must be positive')
    source, output = args.input.resolve(), args.output.resolve()
    if source == output or source in output.parents:
        parser.error('Output must be outside the input tree')
    if output.exists():
        parser.error('Choose a new output directory')
    files = [source] if source.is_file() else sorted(source.rglob('*.parquet'))
    if not files:
        parser.error('No Parquet files found')
    config = {key: value for key, value in vars(args).items() if key not in ('input','output','batch_size')}
    output.mkdir(parents=True)
    report = dict(config=config, script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  status='RUNNING', files=[])
    try:
        for file in files:
            relative = file.relative_to(source) if source.is_dir() else Path(file.name)
            report['files'].append(select_file(file, output / relative, config, args.batch_size))
            print('SELECTED', relative, flush=True)
        report['status'] = 'COMPLETE'
    except BaseException as error:
        report['status'] = 'FAILED'
        report['error'] = repr(error)
        raise
    finally:
        (output / 'event_cut_report.json').write_text(json.dumps(report, indent=2), encoding='utf-8')


if __name__ == '__main__':
    main()
