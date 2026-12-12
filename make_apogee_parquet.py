#!/usr/bin/env python
"""
Convert APOGEE DRP summary files (allStar / allVisit FITS) for one reduction version
into Parquet files that the APOGEE explorer app (app.py) reads with DuckDB.

Usage:
    python make_apogee_parquet.py VERSION --allstar FILE [FILE ...] --allvisit FILE [FILE ...]
                                  --outdir DIR

    VERSION   reduction version, e.g. daily or 1.6 (recorded in the output metadata)
    --allstar / --allvisit
              one or more FITS files; several files (e.g. the per-telescope
              allStar-daily-apo25m.fits and allStar-daily-lco25m.fits) are concatenated
    --outdir  output directory; by convention <redux>/<VERSION>/explorer, which is where
              the app looks (default: parquet/<VERSION>/explorer next to this script)

Example (at Utah; the pipeline can run the same after its summary step):
    R=$APOGEE_REDUX
    python make_apogee_parquet.py 1.6 \\
        --allstar  $R/1.6/summary/allStar-1.6-apo25m.fits  $R/1.6/summary/allStar-1.6-lco25m.fits \\
        --allvisit $R/1.6/summary/allVisit-1.6-apo25m.fits $R/1.6/summary/allVisit-1.6-lco25m.fits \\
        --outdir   $R/1.6/explorer

Output, in outdir:
    allstar.parquet    one row per star+telescope, sorted by apogee_id
    allvisit.parquet   one row per visit, sorted by apogee_id, mjd
    flags.csv          STARFLAG/VISITFLAG bit table (bit, name, level, description)
    meta.json          version, source files, row counts, creation time
Each FITS file is converted on its own (memory-mapped) into outdir/_parts/, and the parts
are then merged and sorted, so memory use stays well below the size of the FITS files.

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
        # FITS strings are fixed-width bytes padded with blanks/NULs (up to ~300 chars).
        # Go bytes -> Arrow directly: converting to numpy unicode first would take 4 bytes
        # per padded character, several GB for a wide allVisit column.
        a = pa.array(x, type=pa.binary()).cast(pa.string()) if kind == 'S' else pa.array(x)
        a = pc.utf8_trim(a, characters=' \x00')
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


def fits_to_part(fitsfile, kind, part):
    """Convert one FITS table (HDU 1) to an unsorted Parquet 'part' file.

    The FITS file is memory-mapped and converted column by column, so memory use stays
    well below the file size. Parts of one table are merged and sorted by merge_parts().
    """
    t0 = time.time()
    with fits.open(fitsfile, memmap=True) as h:
        data = h[1].data
        cols = {c.lower(): column_to_arrow(c.lower(), data[c]) for c in data.columns.names}
        n = len(data)
        del data
    t = add_flag_bits(pa.table(cols), kind)
    del cols
    pq.write_table(t, part, compression='zstd', row_group_size=100_000)
    print(f'  {os.path.basename(fitsfile)}: {n:,} rows, {t.num_columns} columns, '
          f'{time.time() - t0:.0f}s', flush=True)


def merge_parts(parts, kind, version, out, source_files):
    """Concatenate part files, sort, and write the final table. Returns (nrows, ncols)."""
    t = pa.concat_tables([pq.read_table(p) for p in parts],
                         promote_options='permissive').unify_dictionaries()
    t = sort_table(t, kind)
    t = t.replace_schema_metadata({'version': version, 'kind': kind,
                                   'source_files': ','.join(map(os.path.basename, source_files))})
    pq.write_table(t, out, compression='zstd', row_group_size=100_000)
    return t.num_rows, t.num_columns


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


def part_path(outdir, kind, fitsfile):
    d = os.path.join(outdir, '_parts')
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, f'{kind}__{os.path.basename(fitsfile)}.parquet')


def finish_table(version, kind, files, outdir):
    """Merge the parts of one table (one per FITS file) into outdir/<kind>.parquet.

    The table is written under a temporary name and renamed into place, so a reader
    (the app) never sees a half-written file when the pipeline regenerates it.
    """
    parts = [part_path(outdir, kind, f) for f in files]
    out = os.path.join(outdir, f'{kind}.parquet')
    tmp = out + '.tmp'
    nrows, ncols = merge_parts(parts, kind, version, tmp, files)
    os.replace(tmp, out)
    for p in parts:
        os.remove(p)
    if not os.listdir(os.path.dirname(parts[0])):
        os.rmdir(os.path.dirname(parts[0]))
    print(f'  wrote {out}: {nrows:,} rows, {ncols} columns, {os.path.getsize(out) / 1e6:.0f} MB',
          flush=True)
    mfile = os.path.join(outdir, 'meta.json')
    meta = json.load(open(mfile)) if os.path.exists(mfile) else {}
    meta['version'] = version
    meta['created'] = datetime.datetime.now().isoformat(timespec='seconds')
    meta[kind] = dict(source_files=[os.path.abspath(f) for f in files], nrows=nrows,
                      ncols=ncols, bytes=os.path.getsize(out))
    with open(mfile + '.tmp', 'w') as f:
        json.dump(meta, f, indent=1)
    os.replace(mfile + '.tmp', mfile)


def write_flags(outdir):
    """The STARFLAG/VISITFLAG bit table, next to the tables that use it."""
    rows = ['bit,name,level,description'] + [f'{b},{n},{lv},"{d}"' for b, (n, lv, d)
                                             in enumerate(STARFLAG) if n]
    with open(os.path.join(outdir, 'flags.csv'), 'w') as f:
        f.write('\n'.join(rows) + '\n')


def convert(version, allstar, allvisit, outdir):
    os.makedirs(outdir, exist_ok=True)
    for kind, files in (('allstar', allstar), ('allvisit', allvisit)):
        if not files:
            continue
        print(f'{kind}:', flush=True)
        for f in files:
            fits_to_part(f, kind, part_path(outdir, kind, f))
        finish_table(version, kind, files, outdir)
    write_flags(outdir)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('version')
    p.add_argument('--allstar', nargs='+', default=[])
    p.add_argument('--allvisit', nargs='+', default=[])
    p.add_argument('--outdir', help='default: parquet/<version>/explorer next to this script')
    a = p.parse_args()
    if not (a.allstar or a.allvisit):
        p.error('give --allstar and/or --allvisit')
    outdir = a.outdir or os.path.join(os.path.dirname(os.path.abspath(__file__)), 'parquet',
                                      a.version, 'explorer')
    convert(a.version, a.allstar, a.allvisit, outdir)
