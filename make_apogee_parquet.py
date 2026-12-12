#!/usr/bin/env python
"""
Convert APOGEE DRP summary files (allStar / allVisit FITS) for one reduction version
into Parquet files that the APOGEE explorer app (app/app.py) reads with DuckDB.

Usage:
    python make_apogee_parquet.py VERSION --allstar FILE [FILE ...] --allvisit FILE [FILE ...]
                                  [--outdir parquet]

    VERSION   reduction label as shown in the app, e.g. daily or 1.6
    --allstar / --allvisit
              one or more FITS files; several files (e.g. the per-telescope
              allStar-daily-apo25m.fits and allStar-daily-lco25m.fits) are concatenated

Example (at Utah):
    python make_apogee_parquet.py 1.6 \\
        --allstar  $APOGEE_REDUX/1.6/summary/allStar-1.6.fits \\
        --allvisit $APOGEE_REDUX/1.6/summary/allVisit-1.6.fits --outdir parquet

Output, per version:
    outdir/<VERSION>/allstar.parquet    one row per star+telescope, sorted by apogee_id
    outdir/<VERSION>/allvisit.parquet   one row per visit, sorted by apogee_id, mjd
    outdir/<VERSION>/meta.json          source files, row counts, creation time
and, shared by all versions:
    outdir/flags.csv                    STARFLAG/VISITFLAG bit table (bit, name, level, description)
    outdir/versions.json                list of versions present in outdir (the app's menu)

What the conversion does:
  * column names are lower-case (they already are in the SDSS-V DRP files)
  * float columns become float32, except positions and times (ra, dec, glon, glat, jd, ...)
  * sentinel values (<= -9999, and 99.99 for 2MASS magnitudes) and NaN become NULL, so
    SQL aggregates ignore them
  * strings are stripped; repetitive ones (telescope, field, carton, ...) are dictionary-encoded
  * starflag / andflag / visitflag are unpacked into one BOOLEAN column per named bit,
    e.g. starflag_rv_fail, visitflag_low_snr, so a flag cut is a plain WHERE clause
  * rows are sorted by apogee_id so a single star (and its visits) is read from one row
    group, which keeps per-star lookups fast when the files are read over HTTPS
"""
import argparse
import datetime
import json
import os
import time

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from astropy.io import fits

# STARFLAG bits (apogee_drp.utils.bitmask.StarBitMask); VISITFLAG uses the same mask.
STARFLAG = [
    ('BAD_PIXELS', 1, 'Spectrum has many bad pixels (>20%)'),
    ('COMMISSIONING', 0, 'Commissioning data, non-standard configuration, poor LSF'),
    ('BRIGHT_NEIGHBOR', 0, 'Star has neighbor more than 10 times brighter'),
    ('VERY_BRIGHT_NEIGHBOR', 1, 'Star has neighbor more than 100 times brighter'),
    ('LOW_SNR', 0, 'Spectrum has low S/N (S/N<5)'),
    ('', 0, ''), ('', 0, ''), ('', 0, ''), ('', 0, ''),
    ('PERSIST_HIGH', 0, '>20% of pixels in high persistence region'),
    ('PERSIST_MED', 0, '>20% of pixels in medium persistence region'),
    ('PERSIST_LOW', 0, '>20% of pixels in low persistence region'),
    ('PERSIST_JUMP_POS', 0, 'Obvious positive jump in blue chip'),
    ('PERSIST_JUMP_NEG', 0, 'Obvious negative jump in blue chip'),
    ('', 0, ''), ('', 0, ''),
    ('SUSPECT_RV_COMBINATION', 0, 'RVs from synthetic and combined templates differ by ~2 km/s'),
    ('SUSPECT_BROAD_LINES', 0, 'Cross-correlation peak broader than template autocorrelation'),
    ('BAD_RV_COMBINATION', 1, 'RVs from synthetic and combined templates differ by ~10 km/s'),
    ('RV_REJECT', 0, 'Visit rejected: cross-correlation RV differs significantly from LSQ RV'),
    ('RV_SUSPECT', 0, 'Visit suspect (but used): cross-correlation RV differs slightly from LSQ RV'),
    ('MULTIPLE_SUSPECT', 0, 'Suspect multiple components in the cross-correlation'),
    ('RV_FAIL', 1, 'RV failure'),
    ('SUSPECT_ROTATION', 0, 'Suspect rotation: broad cross-correlation peak'),
    ('MTPFLUX_LT_75', 0, 'Fiber in MTP block with relative flux < 0.75'),
    ('MTPFLUX_LT_50', 0, 'Fiber in MTP block with relative flux < 0.5'),
]
FLAG_COLUMNS = {'allstar': ['starflag', 'andflag'], 'allvisit': ['visitflag']}

# kept as float64 (precision matters); every other float becomes float32
FLOAT64 = {'ra', 'dec', 'glon', 'glat', 'ra_sdss_id', 'dec_sdss_id', 'jd', 'delta_ra',
           'delta_dec', 'bc', 'vrad', 'vrel', 'xcorr_vrad', 'xcorr_vrel'}
# strings worth dictionary-encoding (few distinct values, many rows)
DICT_STRINGS = {'telescope', 'apred_vers', 'survey', 'field', 'programname', 'src_h',
                'targ_pm_src', 'pm_src', 'firstcarton', 'cadence', 'program', 'category',
                'gaia_release', 'starflags', 'andflags', 'visitflags', 'targflags', 'vtype'}
MAGS = {'jmag', 'hmag', 'kmag', 'jerr', 'herr', 'kerr'}
SENTINELS = (-9999, -9999.99, -999999, -999999.0, -99999, -9999.9, 999999)


def flag_name(name):
    return name.lower()


def column_to_arrow(name, x):
    """One FITS column -> Arrow array with the conventions above."""
    x = np.asarray(x)
    if x.dtype.byteorder not in ('=', '|'):
        x = x.astype(x.dtype.newbyteorder('='))
    if x.ndim > 1:  # array-valued column (e.g. rv_components): list<float32>
        flat = x.reshape(len(x), -1).astype(np.float32)
        return pa.FixedSizeListArray.from_arrays(pa.array(flat.ravel()), flat.shape[1])
    kind = x.dtype.kind
    if kind in 'SU':
        a = pc.utf8_trim_whitespace(pa.array(x.astype(str)))
        a = pc.if_else(pc.equal(a, ''), pa.scalar(None, pa.string()), a)
        return a.dictionary_encode() if name in DICT_STRINGS else a
    if kind == 'f':
        bad = ~np.isfinite(x) | np.isin(x, SENTINELS) | (x <= -9999)
        if name in MAGS:
            bad |= x >= 99  # 2MASS null magnitude is 99.99
        dt = np.float64 if name in FLOAT64 else np.float32
        return pa.array(x.astype(dt), mask=bad)
    if kind in 'iu':
        bad = np.isin(x, (-9999, -999999)) if kind == 'i' else None
        if name in ('mjd', 'fiberid', 'nvisits', 'ngoodvisits', 'ngoodrvs', 'n_components',
                    'mjdbeg', 'mjdend', 'brightneicount', 'healpix'):
            return pa.array(x.astype(np.int32), mask=bad)
        return pa.array(x.astype(np.int64), mask=bad)
    if kind == 'b':
        return pa.array(x)
    raise TypeError(f'{name}: unsupported dtype {x.dtype}')


def read_fits(files):
    """Concatenate HDU 1 of several FITS tables into one Arrow table."""
    tables = []
    for f in files:
        t0 = time.time()
        data = fits.getdata(f, 1)
        cols = {}
        for c in data.columns.names:
            cols[c.lower()] = column_to_arrow(c.lower(), data[c])
        tables.append(pa.table(cols))
        print(f'  read {f}: {len(data):,} rows, {len(cols)} columns, {time.time() - t0:.0f}s',
              flush=True)
        del data
    if len(tables) == 1:
        return tables[0]
    return pa.concat_tables(tables, promote_options='permissive').unify_dictionaries()


def add_flag_bits(table, kind):
    for fc in FLAG_COLUMNS[kind]:
        if fc not in table.column_names:
            continue
        v = table[fc].to_numpy(zero_copy_only=False)
        v = np.nan_to_num(v.astype(np.float64), nan=0).astype(np.int64)
        for bit, (name, _, _) in enumerate(STARFLAG):
            if name:
                table = table.append_column(f'{fc}_{flag_name(name)}',
                                            pa.array((v >> bit) & 1 == 1))
    return table


def sort_table(table, kind):
    keys = [('apogee_id', 'ascending')]
    if kind == 'allstar' and 'telescope' in table.column_names:
        keys.append(('telescope', 'ascending'))
    if kind == 'allvisit':
        keys += [(k, 'ascending') for k in ('mjd', 'telescope', 'fiberid')
                 if k in table.column_names]
    # dictionary columns can't be sort keys directly: sort on decoded copies
    sk = pa.table({k: (table[k].cast(pa.string()) if pa.types.is_dictionary(table[k].type)
                       else table[k]) for k, _ in keys})
    return table.take(pc.sort_indices(sk, sort_keys=keys))


def convert(version, allstar, allvisit, outdir):
    vdir = os.path.join(outdir, version)
    os.makedirs(vdir, exist_ok=True)
    meta = dict(version=version, created=datetime.datetime.now().isoformat(timespec='seconds'))
    for kind, files in (('allstar', allstar), ('allvisit', allvisit)):
        if not files:
            continue
        print(f'{kind}:', flush=True)
        t = read_fits(files)
        t = add_flag_bits(t, kind)
        t = sort_table(t, kind)
        t = t.replace_schema_metadata({'version': version, 'kind': kind,
                                       'source_files': ','.join(map(os.path.basename, files))})
        out = os.path.join(vdir, f'{kind}.parquet')
        pq.write_table(t, out, compression='zstd', row_group_size=100_000)
        meta[kind] = dict(source_files=[os.path.abspath(f) for f in files], nrows=t.num_rows,
                          ncols=t.num_columns, bytes=os.path.getsize(out))
        print(f'  wrote {out}: {t.num_rows:,} rows, {t.num_columns} columns, '
              f'{os.path.getsize(out) / 1e6:.0f} MB', flush=True)
    with open(os.path.join(vdir, 'meta.json'), 'w') as f:
        json.dump(meta, f, indent=1)

    # shared files: flag table and the list of versions
    rows = ['bit,name,level,description'] + [f'{b},{n},{lv},"{d}"' for b, (n, lv, d)
                                             in enumerate(STARFLAG) if n]
    with open(os.path.join(outdir, 'flags.csv'), 'w') as f:
        f.write('\n'.join(rows) + '\n')
    vfile = os.path.join(outdir, 'versions.json')
    versions = json.load(open(vfile)) if os.path.exists(vfile) else []
    if version not in versions:
        versions.append(version)
    # 'daily' first, then numbered versions newest first
    versions.sort(key=lambda v: (v != 'daily', [-float(p) if p.isdigit() else 0
                                                for p in v.split('.')]))
    with open(vfile, 'w') as f:
        json.dump(versions, f)
    print('versions:', versions)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('version')
    p.add_argument('--allstar', nargs='+', default=[])
    p.add_argument('--allvisit', nargs='+', default=[])
    p.add_argument('--outdir', default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                     'parquet'))
    a = p.parse_args()
    if not (a.allstar or a.allvisit):
        p.error('give --allstar and/or --allvisit')
    convert(a.version, a.allstar, a.allvisit, a.outdir)
