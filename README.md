# APOGEE DRP explorer

A Streamlit app for browsing the SDSS-V APOGEE DRP summary catalogs, `allStar` and
`allVisit`, for several reduction versions (`daily`, `1.6`, …). You can plot any column,
look at flag statistics, view a star's visits and RV curve, plot its apStar or apVisit
spectrum, and download catalog rows or the spectra themselves. Catalogs and spectra are
read from the SAS, so users log in with their SDSS-V SAS username and password.

The app queries Parquet copies of the catalogs (built by `make_apogee_parquet.py`) with
DuckDB, so it never loads a whole catalog into memory. Over HTTPS DuckDB reads only the
columns and row groups a query needs.

```
make_apogee_parquet.py   FITS allStar/allVisit -> Parquet (run where the FITS files are)
app.py                   the Streamlit app
requirements.txt         its Python dependencies
```

The Parquet tables are not in git. Each reduction version keeps its own next to its
summary files, in `<redux>/<version>/explorer/`, and the app reads them from there over
the SAS, e.g. `https://data.sdss5.org/sas/sdsswork/mwm/apogee/spectro/redux/daily/explorer/`.

## Build the Parquet tables

Run the converter where the FITS summary files are (at Utah), once per version, e.g. after
the pipeline's summary step:

```bash
R=/uufs/chpc.utah.edu/common/home/sdss50/sdsswork/mwm/apogee/spectro/redux
python make_apogee_parquet.py daily \
    --allstar  $R/daily/summary/allStar-daily-apo25m.fits  $R/daily/summary/allStar-daily-lco25m.fits \
    --allvisit $R/daily/summary/allVisit-daily-apo25m.fits $R/daily/summary/allVisit-daily-lco25m.fits \
    --outdir   $R/daily/explorer
```

The per-telescope files are combined into one table. Output in `--outdir`:

```
allstar.parquet    one row per star and telescope, sorted by apogee_id
allvisit.parquet   one row per visit, sorted by apogee_id, mjd
flags.csv          STARFLAG/VISITFLAG bits: bit, name, level, description
meta.json          version, source files, row counts, creation time
```

Each table is written under a temporary name and renamed into place, so rerunning the
converter (e.g. nightly for `daily`) never leaves the app reading a half-written file.

The conversion:
- keeps the DRP's lower-case column names;
- stores floats as float32, except positions, times and velocities (float64);
- turns sentinels (≤ −9999, and 99.99 for 2MASS magnitudes) and NaN into NULL;
- trims the blank padding of the FITS string columns (most of the FITS file size);
- unpacks `starflag`, `andflag` and `visitflag` into one BOOLEAN column per named bit
  (`starflag_rv_fail`, `visitflag_low_snr`, …);
- sorts rows by `apogee_id`, so one star's rows and visits sit in one row group.

It needs numpy, astropy and pyarrow (≥ 14). Each FITS file is memory-mapped and converted
on its own, then the pieces are merged. That needs several GB of RAM for an allVisit, so run
it at Utah rather than on a laptop. At Utah the system Python has no pyarrow; use a venv:

```bash
python -m venv --system-site-packages venv && venv/bin/pip install "pyarrow>=14"
```

For a local copy, the default `--outdir` is `parquet/<version>/explorer/` next to the
script, which is where the app looks when run locally.

## Run locally

```bash
python -m venv --system-site-packages .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/streamlit run app.py
```

If `parquet/<version>/explorer/` next to `app.py` holds tables, the app reads them, with no
login. Otherwise it reads the SAS and asks for your SDSS-V login, as on the deployed app. Spectra always come from the
SAS: locally the app uses your `~/.netrc` entry for `data.sdss5.org` if there is one,
otherwise use the "SAS login" box in the sidebar.

## Settings

Set these as environment variables, or as keys in `.streamlit/secrets.toml` (the
"Secrets" box on Streamlit Community Cloud). None of them is a password.

| setting | default | meaning |
|---|---|---|
| `APOGEE_DATA` | `./parquet` if it holds any `<version>/explorer/*.parquet`, else the SAS | base directory or HTTPS URL of the reductions; tables are read from `<APOGEE_DATA>/<version>/explorer/`. On the SAS: `https://data.sdss5.org/sas/sdsswork/mwm/apogee/spectro/redux` |
| `APOGEE_VERSIONS` | `daily,1.6` | versions offered in the menu, in order; versions without explorer tables are left out |
| `APOGEE_SAS_URL` | `https://data.sdss5.org/sas/sdsswork/mwm/` | base of the catalogs' `uri` column (apStar/apVisit paths) |
| `APOGEE_REQUIRE_LOGIN` | `1` if `APOGEE_DATA` is a URL, else `0` | ask for the SAS login before anything loads |
| `APOGEE_ALLOW_SQL` | `0` if `APOGEE_DATA` is a URL, else `1` | free-form SQL tab and extra-condition box. Keep it off on shared servers: DuckDB SQL can read local files and URLs from the server |
| `APOGEE_EXPORT_LIMIT` | `500000` | maximum rows per catalog download or URL list |
| `APOGEE_ZIP_LIMIT` | `25` | maximum spectra per zip built by the app |

## Deploying on Streamlit Community Cloud

1. This repository contains no data and no credentials, so it can be public.
2. Create the app on share.streamlit.io from this repository, with `app.py` as the
   entry point (it picks up `requirements.txt`). No secrets are needed: with no local
   tables, the app reads the SAS (`https://data.sdss5.org/sas/sdsswork/mwm/apogee/spectro/redux`).
3. Every visitor sees a login screen asking for their SDSS-V authentication (wiki username
   and password). The app checks it against a version's `explorer/meta.json` on the SAS and
   only then shows anything. Versions without explorer tables (for now `1.6`) are left out.

How the login is handled:
- The username and password are kept only in that browser session's memory
  (`st.session_state`). They are not written to disk, logged or cached, and they are dropped
  when the tab closes or the user clicks **Log out**.
- They are sent only to the SAS, over HTTPS, as an HTTP basic-auth header: by `requests` for
  spectra, and through a per-session DuckDB secret for the Parquet files.
- Each browser session has its own DuckDB connection, so one user's login is never used for
  another user's queries. Query results are cached by SQL text and shared, but only
  logged-in sessions can run queries, and every login has the same access.
- The Streamlit server does see the password while the session is open, as any proxy would.
  Users who don't want that can run the app locally.

## What it shows

- **Sidebar**: version, table (allStar/allVisit), telescope, APOGEE IDs, first carton, field,
  sky region, H, S/N, number of visits, MJD, flag bits to exclude or require, vrad, vscatter,
  and the Doppler Teff/log g/[Fe/H].
- **Sky map**: Hammer–Aitoff map in Galactic or equatorial coordinates, colored by count or by
  the mean of any column.
- **Diagrams**: two 2D histograms with any columns on the axes (defaults: Doppler Kiel diagram
  colored by mean [Fe/H], and J−Ks vs H), colored by count or by the mean of a third column.
- **Histograms**: any column, split by telescope.
- **Flags**: fraction of selected rows with each STARFLAG/ANDFLAG/VISITFLAG bit set, and how a
  chosen bit's rate changes with any column.
- **Stars & spectra**: table of the selection. Click a row or type an ID to see the star's
  allStar and allVisit rows and its RV curve, plot an apStar or apVisit spectrum from the
  SAS, and download it.
- **Export**: the selected rows as CSV or Parquet; the apStar/apVisit URLs of the selection,
  with a wget command; a zip of up to `APOGEE_ZIP_LIMIT` spectra; and DuckDB SQL that
  reproduces the selection.
- **SQL** (only when allowed): DuckDB SQL over the `allstar` and `allvisit` views, where
  `{sel}` stands for the current selection.

Charts use one blue ramp for sequential color, plus one color per telescope
(apo25m blue, lco25m orange).
