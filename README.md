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
app/app.py               the Streamlit app
app/requirements.txt     its Python dependencies
parquet/                 converter output (not in git; served from the SAS)
```

## Build the Parquet catalogs

Run the converter once per version, wherever the FITS summary files are (e.g. at Utah):

```bash
python make_apogee_parquet.py 1.6 \
    --allstar  $APOGEE_REDUX/1.6/summary/allStar-1.6.fits \
    --allvisit $APOGEE_REDUX/1.6/summary/allVisit-1.6.fits --outdir parquet
python make_apogee_parquet.py daily \
    --allstar  $APOGEE_REDUX/daily/summary/allStar-daily-apo25m.fits \
               $APOGEE_REDUX/daily/summary/allStar-daily-lco25m.fits \
    --allvisit $APOGEE_REDUX/daily/summary/allVisit-daily-apo25m.fits \
               $APOGEE_REDUX/daily/summary/allVisit-daily-lco25m.fits --outdir parquet
```

(Use whatever the summary file names are for that version; several files are combined.)
Output:

```
parquet/versions.json            versions shown in the app's menu (updated on each run)
parquet/flags.csv                STARFLAG/VISITFLAG bits: bit, name, level, description
parquet/<version>/allstar.parquet
parquet/<version>/allvisit.parquet
parquet/<version>/meta.json      source files, row counts, creation time
```

The conversion:
- keeps the DRP's lower-case column names;
- stores floats as float32, except positions, times and velocities (float64);
- turns sentinels (≤ −9999, and 99.99 for 2MASS magnitudes) and NaN into NULL;
- unpacks `starflag`, `andflag` and `visitflag` into one BOOLEAN column per named bit
  (`starflag_rv_fail`, `visitflag_low_snr`, …);
- sorts rows by `apogee_id`, so one star's rows and visits sit in one row group.

For the 1.4 allStar (1.57M rows) this takes about 2 minutes and gives a 411 MB file.

To deploy, copy the `parquet/` directory to a SAS-visible location, for example
`.../mwm/apogee/spectro/redux/explorer/parquet/`, served as
`https://data.sdss5.org/sas/sdsswork/mwm/apogee/spectro/redux/explorer/parquet`.

## Run locally

```bash
cd app
python -m venv --system-site-packages .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/streamlit run app.py
```

By default the app reads `../parquet` (the converter's default output) with no login. In local mode, a "SAS login" box in the
sidebar is needed only to view or download spectra.

## Settings

Set these as environment variables, or as keys in `.streamlit/secrets.toml` (the
"Secrets" box on Streamlit Community Cloud). None of them is a password.

| setting | default | meaning |
|---|---|---|
| `APOGEE_DATA` | `../parquet` | Parquet base directory or HTTPS URL |
| `APOGEE_SAS_URL` | `https://data.sdss5.org/sas/sdsswork/mwm/` | base of the catalogs' `uri` column (apStar/apVisit paths) |
| `APOGEE_REQUIRE_LOGIN` | `1` if `APOGEE_DATA` is a URL, else `0` | ask for the SAS login before anything loads |
| `APOGEE_ALLOW_SQL` | `0` if `APOGEE_DATA` is a URL, else `1` | free-form SQL tab and extra-condition box. Keep it off on shared servers: DuckDB SQL can read local files and URLs from the server |
| `APOGEE_EXPORT_LIMIT` | `500000` | maximum rows per catalog download or URL list |
| `APOGEE_ZIP_LIMIT` | `25` | maximum spectra per zip built by the app |

## Deploying on Streamlit Community Cloud

1. This repository contains no data and no credentials, so it can be public.
2. Create the app on share.streamlit.io from this repository, with `app/app.py` as the
   entry point (it picks up `app/requirements.txt`), and add to its Secrets:
   ```toml
   APOGEE_DATA = "https://data.sdss5.org/sas/sdsswork/mwm/apogee/spectro/redux/explorer/parquet"
   ```
3. Visitors see a login form. They enter their own SDSS-V SAS username and password; the app
   checks them against `versions.json` on the SAS and only then shows anything.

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
