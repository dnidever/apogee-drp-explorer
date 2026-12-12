"""
APOGEE DRP explorer: a Streamlit app over the allStar / allVisit Parquet files built by
make_apogee_parquet.py, for one or more reduction versions (e.g. daily and 1.6).

Run:
    streamlit run app.py

Environment variables (or the same keys in .streamlit/secrets.toml):
    APOGEE_DATA          base directory or HTTPS URL of the DRP reductions; each version's
                         tables are read from <APOGEE_DATA>/<version>/explorer/
                         (allstar.parquet, allvisit.parquet, flags.csv, meta.json).
                         On the SAS: https://data.sdss5.org/sas/sdsswork/mwm/apogee/spectro/redux
                         (default: ./parquet, next to this file)
    APOGEE_VERSIONS      comma-separated versions offered in the menu, in order; those with
                         no explorer/ tables are left out (default: daily,1.6)
    APOGEE_SAS_URL       base URL that the catalogs' `uri` column is relative to
                         (default: https://data.sdss5.org/sas/sdsswork/mwm/)
    APOGEE_REQUIRE_LOGIN "1" asks for the SDSS SAS username/password before anything loads;
                         default "1" when APOGEE_DATA is a URL, "0" for a local directory
    APOGEE_ALLOW_SQL     "1" enables the free-form SQL tab and the extra-condition box;
                         default "1" for a local directory, "0" when APOGEE_DATA is a URL.
                         Keep it "0" on shared servers: DuckDB SQL can read files and URLs.
    APOGEE_EXPORT_LIMIT  maximum rows per catalog download (default 500000)
    APOGEE_ZIP_LIMIT     maximum spectra per zip download (default 25)

The SAS username/password typed into the login form live only in this browser session's
memory (st.session_state). They are sent, over HTTPS, only to the SAS host, and are never
written to disk or logged.
"""
import base64
import io
import os
import zipfile
from pathlib import Path
from urllib.parse import urlparse

import duckdb
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import requests
import streamlit as st
from astropy.io import fits

HERE = Path(__file__).resolve().parent


def setting(key, default):
    """Environment variable, else Streamlit secret, else default."""
    if key in os.environ:
        return os.environ[key]
    try:
        return str(st.secrets[key])
    except (KeyError, FileNotFoundError, st.errors.StreamlitSecretNotFoundError):
        return default


# Local tables in ./parquet/<version>/explorer/ if any exist (a local run), else the SAS:
# a deployed app needs no settings, and every visitor gets the SAS login screen.
LOCAL_DATA = HERE / 'parquet'
SAS_DATA = 'https://data.sdss5.org/sas/sdsswork/mwm/apogee/spectro/redux'
DATA = setting('APOGEE_DATA', str(LOCAL_DATA) if any(LOCAL_DATA.glob('*/explorer/*.parquet'))
               else SAS_DATA).strip().rstrip('/')
CANDIDATE_VERSIONS = [v.strip() for v in setting('APOGEE_VERSIONS', 'daily,1.6').split(',')
                      if v.strip()]
REMOTE = DATA.startswith(('http://', 'https://'))
SAS_URL = setting('APOGEE_SAS_URL', 'https://data.sdss5.org/sas/sdsswork/mwm/').rstrip('/') + '/'
REQUIRE_LOGIN = setting('APOGEE_REQUIRE_LOGIN', '1' if REMOTE else '0') == '1'
ALLOW_SQL = setting('APOGEE_ALLOW_SQL', '0' if REMOTE else '1') == '1'
EXPORT_LIMIT = int(setting('APOGEE_EXPORT_LIMIT', 500_000))
ZIP_LIMIT = int(setting('APOGEE_ZIP_LIMIT', 25))

# colors (dataviz skill): two categorical hues for the two telescopes, one blue ramp
TEL_COLORS = {'apo25m': '#257de0', 'lco25m': '#f47230'}
OTHER_COLOR = '#8a8a8a'
SEQ = ['#cce3fd', '#b6d5f8', '#9dc8f7', '#84b9f3', '#6aabf1', '#519ced', '#338ced',
       '#257de0', '#2370cd', '#1b64be', '#1757ac', '#0f4a96', '#0e3d7e']
SEQ_SCALE = [[i / (len(SEQ) - 1), c] for i, c in enumerate(SEQ)]

# derived quantities: label -> SQL expression (only offered when their columns exist)
DERIVED = {
    'J − Ks': ('(jmag - kmag)', {'jmag', 'kmag'}),
    'J − H': ('(jmag - hmag)', {'jmag', 'hmag'}),
    'H − Ks': ('(hmag - kmag)', {'hmag', 'kmag'}),
    'BP − RP': ('(gaia_bpmag - gaia_rpmag)', {'gaia_bpmag', 'gaia_rpmag'}),
    'M_H (Gaia plx)': ('(CASE WHEN gaia_plx > 0 THEN hmag + 5 * log10(gaia_plx / 100) END)',
                       {'hmag', 'gaia_plx'}),
    'plx/σ': ('(gaia_plx / nullif(gaia_plx_error, 0))', {'gaia_plx', 'gaia_plx_error'}),
}
# reversed axis by default (magnitudes, Teff, log g)
REVERSED = {'jmag', 'hmag', 'kmag', 'gaia_gmag', 'gaia_bpmag', 'gaia_rpmag', 'rv_teff',
            'rv_logg', 'M_H (Gaia plx)'}
# never offered as plot quantities
SKIP_NUMERIC = {'pk', 'catalogid', 'gaia_sourceid', 'sdss_id', 'apogee_target1',
                'apogee_target2', 'apogee_target3', 'apogee_target4', 'apogee2_target1',
                'apogee2_target2', 'apogee2_target3', 'apogee2_target4', 'sdssv_apogee_target0',
                'starflag', 'andflag', 'visitflag', 'target_id'}
FLAG_PREFIX = {'allstar': ['starflag', 'andflag'], 'allvisit': ['visitflag']}
DEFAULT_EXPORT = {
    'allstar': ['apogee_id', 'telescope', 'ra', 'dec', 'glon', 'glat', 'hmag', 'jmag', 'kmag',
                'snr', 'nvisits', 'ngoodvisits', 'vrad', 'verr', 'vscatter', 'rv_teff',
                'rv_logg', 'rv_feh', 'starflags', 'firstcarton', 'sdss_id', 'uri'],
    'allvisit': ['apogee_id', 'telescope', 'field', 'plate', 'mjd', 'fiberid', 'ra', 'dec',
                 'hmag', 'snr', 'vrad', 'vrelerr', 'rv_teff', 'rv_logg', 'rv_feh',
                 'visitflags', 'jd', 'uri'],
}

st.set_page_config(page_title='APOGEE DRP explorer', layout='wide')


# --- SAS login --------------------------------------------------------------------------
def auth():
    return st.session_state.get('auth')


def netrc_auth(host):
    """(login, password) from ~/.netrc for host, local runs only (never when a login is
    required, as on a shared server)."""
    if REQUIRE_LOGIN or not host:
        return None
    import netrc
    try:
        a = netrc.netrc().authenticators(host)
    except (OSError, netrc.NetrcParseError):
        return None
    return (a[0], a[2]) if a else None


def netrc_ok():
    """Local runs only: ~/.netrc has an entry for the SAS host (requests then uses it)."""
    return netrc_auth(urlparse(SAS_URL).hostname) is not None


def sas_access():
    """True if spectra can be fetched: a login in this session, or a local ~/.netrc."""
    return bool(auth()) or netrc_ok()


def check_login(user, password):
    """True if the SAS accepts these credentials (HTTP basic auth)."""
    # Any version's meta.json will do; locally, check against the SAS itself.
    urls = ([f'{DATA}/{v}/explorer/meta.json' for v in CANDIDATE_VERSIONS] if REMOTE
            else [SAS_URL])
    code = None
    try:
        for url in urls:
            r = requests.get(url, auth=(user, password), timeout=20, stream=True)
            r.close()
            code = r.status_code
            if code in (200, 401, 403):
                break
        return code == 200, code
    except requests.RequestException as e:
        return False, str(e)


def login_form(where):
    with where.form('login', clear_on_submit=True):
        st.markdown('**SDSS-V authentication**')
        user = st.text_input('SDSS-V wiki username', autocomplete='username')
        pw = st.text_input('SDSS-V wiki password', type='password', autocomplete='current-password')
        if st.form_submit_button('Log in', type='primary'):
            ok, code = check_login(user, pw)
            if ok:
                st.session_state['auth'] = (user, pw)
                st.session_state.pop('con', None)
                st.rerun()
            st.error('The SAS rejected that username or password. Use your SDSS-V wiki login.'
                     if code == 401 else f'Login failed ({code}).')


if REQUIRE_LOGIN and not auth():
    st.title('APOGEE DRP explorer')
    st.write('The APOGEE DRP catalogs and spectra are proprietary SDSS-V data on the Science '
             'Archive Server. Enter your **SDSS-V authentication** (wiki username and password) '
             'to continue. They are checked against the SAS and kept only for this browser '
             'session: they are not stored, logged or shared with other users.')
    login_form(st.columns([1, 1])[0])
    st.stop()


# --- data access ------------------------------------------------------------------------
def sql_str(s):
    return "'" + str(s).replace("'", "''") + "'"


def basic_header(user_pw):
    return 'Basic ' + base64.b64encode(f'{user_pw[0]}:{user_pw[1]}'.encode()).decode()


def connection():
    """One DuckDB connection per browser session, so each holds only its own login."""
    con = st.session_state.get('con')
    if con is None:
        con = duckdb.connect()
        if REMOTE:
            con.execute('INSTALL httpfs; LOAD httpfs;')
            u = urlparse(DATA)
            cred = auth() or netrc_auth(u.hostname)
            if cred:
                con.execute(f"CREATE SECRET sas (TYPE http, SCOPE {sql_str(f'{u.scheme}://{u.netloc}')}, "
                            f"EXTRA_HTTP_HEADERS MAP {{'Authorization': {sql_str(basic_header(cred))}}})")
        st.session_state['con'] = con
    return con


@st.cache_data(show_spinner='Querying…', max_entries=300)
def _run(sql, _con):
    return _con.cursor().execute(sql).df()


def run(sql):
    # The cache is keyed on the SQL only and shared between sessions; every session that
    # can reach this point is logged in, and all logins have the same access.
    return _run(sql, connection())


def http_get(url):
    r = requests.get(url, auth=auth(), timeout=60)
    r.raise_for_status()
    return r.content


@st.cache_data(show_spinner=False)
def _read_small(url):
    return http_get(url) if url.startswith('http') else Path(url).read_bytes()


def read_small(url):
    return _read_small(url)


@st.cache_data(show_spinner='Downloading spectrum from the SAS…', max_entries=100)
def _fetch_file(url):
    return http_get(url)


def fetch_file(url):
    if not sas_access():
        raise PermissionError('Log in to the SAS (sidebar) to fetch spectra.')
    return _fetch_file(url)


def version_dir(version):
    return f'{DATA}/{version}/explorer'


def table_file(version, kind):
    return f'{version_dir(version)}/{kind}.parquet'


def flag_table(version):
    try:
        return pd.read_csv(io.BytesIO(read_small(f'{version_dir(version)}/flags.csv')))
    except Exception:  # noqa: BLE001 - no bit table: the Flags tab just says so
        return pd.DataFrame(columns=['bit', 'name', 'level', 'description'])


@st.cache_data
def _schema(path, _con):
    return _con.execute(f'DESCRIBE SELECT * FROM read_parquet({sql_str(path)})').df()


def schema(path):
    return _schema(path, connection())


def exists(path):
    try:
        schema(path)
        return True
    except duckdb.Error:
        return False


def fmt(x):
    if x is None or not np.isfinite(x):
        return '–'
    if abs(x) >= 1e6:
        return f'{x / 1e6:.2f} M'
    if abs(x) >= 1e4:
        return f'{x / 1e3:.1f} k'
    return f'{x:,.0f}' if abs(x) >= 100 else f'{x:.3g}'


# --- sidebar: version, table and the selection ----------------------------------------------
VERSIONS = [v for v in CANDIDATE_VERSIONS
            if exists(table_file(v, 'allstar')) or exists(table_file(v, 'allvisit'))]
if not VERSIONS:
    looked = ', '.join(f'`{version_dir(v)}/`' for v in CANDIDATE_VERSIONS)
    st.error(f'No explorer tables found. Looked in {looked}.')
    if not REMOTE:
        st.markdown(
            '**The app has no data source configured.** The Parquet tables are not stored in '
            'the git repository. Set `APOGEE_DATA` to the SAS URL of the DRP reductions; on '
            'Streamlit Community Cloud this goes under *App settings → Secrets*:')
        st.code('APOGEE_DATA = "https://data.sdss5.org/sas/sdsswork/mwm/apogee/spectro/redux"',
                language='toml')
        st.markdown('Running locally, you can instead build the tables into '
                    '`parquet/<version>/explorer/` next to `app.py` with '
                    '`make_apogee_parquet.py` (see the README).')
    else:
        st.markdown('Check that `APOGEE_DATA` is the URL of the reduction directory (the one '
                    'holding `daily/`, `1.6/`, …), that `APOGEE_VERSIONS` names the versions, '
                    'and that each has `explorer/allstar.parquet` and/or '
                    '`explorer/allvisit.parquet`.')
    st.stop()

sb = st.sidebar
sb.title('APOGEE DRP explorer')
c1, c2 = sb.columns(2)
version = c1.selectbox('Version', VERSIONS)
FLAGS = flag_table(version)
kind_label = c2.radio('Table', ['allStar', 'allVisit'], horizontal=False)
kind = kind_label.lower()
PATH = table_file(version, kind)
if not exists(PATH):
    st.warning(f'No {kind_label} table for version {version} ({PATH}).')
    st.stop()
SCHEMA = schema(PATH)
COLS = SCHEMA.column_name.tolist()
COLSET = set(COLS)
NUMERIC = [c for c, t in zip(SCHEMA.column_name, SCHEMA.column_type)
           if t in ('FLOAT', 'DOUBLE', 'INTEGER', 'BIGINT', 'SMALLINT')
           and c not in SKIP_NUMERIC]
Q = {c: c for c in NUMERIC}
Q.update({k: e for k, (e, need) in DERIVED.items() if need <= COLSET})
QK = list(Q)
FROM = f'read_parquet({sql_str(PATH)})'
PLAIN = [c for c in COLS if not c.startswith(('starflag_', 'andflag_', 'visitflag_'))]

conds = []


def rng_cond(col, lo, hi, full):
    if (lo, hi) != full:
        conds.append(f'{col} BETWEEN {lo} AND {hi}')


with sb.expander('Targets', expanded=True):
    if 'telescope' in COLSET:
        tels = run(f'SELECT DISTINCT telescope FROM {FROM} ORDER BY 1').telescope.dropna().tolist()
        tsel = st.multiselect('Telescope', tels, default=tels)
        if len(tsel) < len(tels):
            conds.append(f"telescope IN ({', '.join(map(sql_str, tsel)) or 'NULL'})")
    ids = st.text_area('APOGEE IDs (one per line or comma-separated; blank = all)', height=68,
                       placeholder='2M00000007-0529397')
    idlist = [s.strip() for s in ids.replace(',', '\n').split('\n') if s.strip()]
    if idlist:
        conds.append(f"apogee_id IN ({', '.join(map(sql_str, idlist))})")
    if 'firstcarton' in COLSET:
        cartons = run(f'SELECT firstcarton, count(*) AS n FROM {FROM} '
                      'GROUP BY 1 ORDER BY n DESC').firstcarton.dropna().tolist()
        csel = st.multiselect('First carton (blank = all)', cartons)
        if csel:
            conds.append(f"firstcarton IN ({', '.join(map(sql_str, csel))})")
    if 'field' in COLSET:
        fsel = st.text_input('Field names (comma-separated; blank = all)')
        if fsel.strip():
            conds.append(f"field IN ({', '.join(sql_str(s.strip()) for s in fsel.split(',') if s.strip())})")

with sb.expander('Region'):
    coord = st.radio('Coordinates', ['Galactic', 'Equatorial'], horizontal=True, key='regco')
    lon, lat = ('glon', 'glat') if coord == 'Galactic' else ('ra', 'dec')
    lr = st.slider(f'{lon} (deg)', 0.0, 360.0, (0.0, 360.0), 0.5)
    br = st.slider(f'{lat} (deg)', -90.0, 90.0, (-90.0, 90.0), 0.5)
    if {lon, lat} <= COLSET:
        rng_cond(lon, *lr, (0.0, 360.0))
        rng_cond(lat, *br, (-90.0, 90.0))

with sb.expander('Data quality', expanded=True):
    if 'hmag' in COLSET:
        hr = st.slider('H mag', 0.0, 18.0, (0.0, 18.0), 0.1)
        rng_cond('hmag', *hr, (0.0, 18.0))
    if 'snr' in COLSET:
        smin = st.number_input('Minimum S/N', 0.0, 10000.0, 0.0, 5.0)
        if smin > 0:
            conds.append(f'snr >= {smin}')
    if 'nvisits' in COLSET:
        nmin = st.number_input('Minimum visits', 1, 200, 1)
        if nmin > 1:
            conds.append(f'nvisits >= {nmin}')
    if 'mjd' in COLSET:
        m = run(f'SELECT min(mjd) AS a, max(mjd) AS b FROM {FROM}').iloc[0]
        if pd.notna(m.a) and m.b > m.a:
            mr = st.slider('MJD', int(m.a), int(m.b), (int(m.a), int(m.b)))
            rng_cond('mjd', *mr, (int(m.a), int(m.b)))
    bits = [b for b in FLAGS.name if any(f'{p}_{b.lower()}' in COLSET for p in FLAG_PREFIX[kind])]
    fcol = FLAG_PREFIX[kind][0]
    excl = st.multiselect(f'Exclude if {fcol.upper()} has any of', bits,
                          help='Bit definitions are on the Flags tab.')
    req = st.multiselect(f'Require {fcol.upper()} to have all of', bits)
    if excl:
        conds.append('NOT (' + ' OR '.join(f'{fcol}_{b.lower()}' for b in excl) + ')')
    for b in req:
        conds.append(f'{fcol}_{b.lower()}')

with sb.expander('RV and Doppler parameters'):
    if 'vrad' in COLSET:
        vr = st.slider('vrad (km/s)', -1000.0, 1000.0, (-1000.0, 1000.0), 5.0)
        rng_cond('vrad', *vr, (-1000.0, 1000.0))
    if 'vscatter' in COLSET:
        vs = st.number_input('Maximum vscatter (km/s; 0 = no cut)', 0.0, 1000.0, 0.0, 0.5)
        if vs > 0:
            conds.append(f'vscatter <= {vs}')
    if 'rv_teff' in COLSET:
        tr = st.slider('rv_teff (K)', 3000, 40000, (3000, 40000), 100)
        rng_cond('rv_teff', *tr, (3000, 40000))
    if 'rv_logg' in COLSET:
        gr = st.slider('rv_logg', 0.0, 5.5, (0.0, 5.5), 0.1)
        rng_cond('rv_logg', *gr, (0.0, 5.5))
    if 'rv_feh' in COLSET:
        fr = st.slider('rv_feh', -2.5, 1.0, (-2.5, 1.0), 0.05)
        rng_cond('rv_feh', *fr, (-2.5, 1.0))

if ALLOW_SQL:
    extra = sb.text_input('Extra SQL condition', placeholder='e.g. gaia_plx > 1 AND jmag - kmag > 0.5')
    if extra.strip():
        conds.append(f'({extra})')

if REMOTE or REQUIRE_LOGIN:
    if auth():
        if sb.button(f'Log out ({auth()[0]})'):
            st.session_state.clear()
            st.rerun()
else:
    with sb.expander('SAS login (for spectra)', expanded=False):
        if netrc_ok() and not auth():
            st.write(f'Using your ~/.netrc entry for {urlparse(SAS_URL).hostname}.')
        elif auth():
            st.write(f'Logged in as **{auth()[0]}**.')
            if st.button('Log out'):
                st.session_state.pop('auth', None)
                st.rerun()
        else:
            login_form(st)

WHERE = ' AND '.join(f'({c})' for c in conds) if conds else 'TRUE'

# --- header & summary --------------------------------------------------------------------------
try:
    tot = run(f'SELECT count(*) AS n, count(DISTINCT apogee_id) AS nstar FROM {FROM} WHERE {WHERE}').iloc[0]
    alltot = run(f'SELECT count(*) AS n FROM {FROM}').iloc[0]
except duckdb.Error as e:
    st.error(f'Query error: {e}')
    st.stop()
nrows, nstar = int(tot.n), int(tot.nstar)

st.title(f'APOGEE {kind_label} · {version}')
mc = st.columns(4)
mc[0].metric('Rows selected', fmt(nrows))
mc[1].metric('Unique APOGEE IDs', fmt(nstar))
mc[2].metric(f'Rows in {kind_label}', fmt(int(alltot.n)))
mc[3].metric('Selected fraction', f'{nrows / alltot.n:.1%}' if alltot.n else '–')
if nrows == 0:
    st.info('No rows pass the current cuts.')
    st.stop()

tabs = st.tabs(['Sky map', 'Diagrams', 'Histograms', 'Flags', 'Stars & spectra', 'Export'] +
               (['SQL'] if ALLOW_SQL else []))


# --- sky map (Hammer–Aitoff, binned in projected coordinates) ---------------------------------
def hammer_sql(lon_c, lat_c):
    """SQL for Hammer–Aitoff x, y (lon centered on 0, increasing to the left)."""
    lw = f'radians((({lon_c} + 180) % 360) - 180)'
    bb = f'radians({lat_c})'
    z = f'sqrt(1 + cos({bb}) * cos({lw} / 2))'
    return (f'(2 * sqrt(2) * cos({bb}) * sin({lw} / 2) / {z})', f'(sqrt(2) * sin({bb}) / {z})')


def hammer_np(lon_d, lat_d):
    lw = np.radians((np.asarray(lon_d) + 180) % 360 - 180)
    bb = np.radians(lat_d)
    z = np.sqrt(1 + np.cos(bb) * np.cos(lw / 2))
    return 2 * np.sqrt(2) * np.cos(bb) * np.sin(lw / 2) / z, np.sqrt(2) * np.sin(bb) / z


def hammer_inv(x, y):
    z = np.sqrt(np.clip(1 - (x / 4) ** 2 - (y / 2) ** 2, 0, None))
    lon_d = np.degrees(2 * np.arctan2(z * x, 2 * (2 * z ** 2 - 1)))
    lat_d = np.degrees(np.arcsin(np.clip(z * y, -1, 1)))
    return lon_d % 360, lat_d


with tabs[0]:
    c1, c2, c3, c4 = st.columns([1, 2, 1, 1])
    mco = c1.radio('Frame', ['Galactic', 'Equatorial'], key='mapframe')
    color_by = c2.selectbox('Color by', ['Count'] + [f'Mean {k}' for k in QK], key='mapcolor')
    nbx = c3.slider('Resolution', 60, 400, 200, 20, key='mapnb')
    logc = c4.checkbox('Log count', True, key='maplog', disabled=color_by != 'Count')
    mlon, mlat = ('glon', 'glat') if mco == 'Galactic' else ('ra', 'dec')
    xs_, ys_ = hammer_sql(mlon, mlat)
    X0, X1, Y0, Y1 = -2 * np.sqrt(2), 2 * np.sqrt(2), -np.sqrt(2), np.sqrt(2)
    nby = nbx // 2
    dx, dy = (X1 - X0) / nbx, (Y1 - Y0) / nby
    ce = f', avg({Q[color_by[5:]]}) AS cval, count({Q[color_by[5:]]}) AS nc' if color_by != 'Count' else ''
    b = run(f'SELECT least(floor(({xs_} - {X0}) / {dx}), {nbx - 1})::INT AS ix, '
            f'least(floor(({ys_} - {Y0}) / {dy}), {nby - 1})::INT AS iy, count(*) AS n {ce} '
            f'FROM {FROM} WHERE {WHERE} AND {mlon} IS NOT NULL AND {mlat} IS NOT NULL GROUP BY ALL')
    z = np.full((nby, nbx), np.nan)
    if color_by == 'Count':
        z[b.iy, b.ix] = np.log10(b.n) if logc else b.n
        ztitle = 'log₁₀ N' if logc else 'N'
    else:
        z[b.iy, b.ix] = np.where(b.nc >= 2, b.cval, np.nan)
        ztitle = color_by[5:]
    xc, yc = X0 + dx * (np.arange(nbx) + 0.5), Y0 + dy * (np.arange(nby) + 0.5)
    gx, gy = np.meshgrid(xc, yc)
    glon_, glat_ = hammer_inv(gx, gy)
    cd = np.dstack([glon_, glat_])
    finite = z[np.isfinite(z)]
    zmin, zmax = (np.percentile(finite, [1, 99]) if finite.size else (0, 1))
    fig = go.Figure(go.Heatmap(
        x=xc, y=yc, z=z, customdata=cd, colorscale=SEQ_SCALE, zmin=zmin, zmax=zmax,
        hoverongaps=False, colorbar=dict(title=dict(text=ztitle, side='right'), thickness=12),
        hovertemplate=f'{mlon} %{{customdata[0]:.1f}}, {mlat} %{{customdata[1]:.1f}}<br>'
                      f'{ztitle} %{{z:.3g}}<extra></extra>'))
    # graticule and outline
    for L in range(-180, 181, 60):
        gx_, gy_ = hammer_np(np.full(91, L if L != 180 else 179.999), np.linspace(-90, 90, 91))
        fig.add_trace(go.Scatter(x=gx_, y=gy_, mode='lines', hoverinfo='skip', showlegend=False,
                                 line=dict(color='rgba(140,140,140,0.5)', width=0.6)))
    for B in range(-60, 61, 30):
        gx_, gy_ = hammer_np(np.linspace(-179.999, 179.999, 181), np.full(181, B))
        fig.add_trace(go.Scatter(x=gx_, y=gy_, mode='lines', hoverinfo='skip', showlegend=False,
                                 line=dict(color='rgba(140,140,140,0.5)', width=0.6)))
    for L in (-120, -60, 0, 60, 120):
        tx, ty = hammer_np(L, 0)
        fig.add_annotation(x=float(tx), y=float(ty), text=f'{L % 360}°', showarrow=False,
                           font=dict(size=10, color='#8a8a8a'), yshift=-8)
    fig.update_layout(height=520, margin=dict(l=10, r=10, t=10, b=10), plot_bgcolor='rgba(0,0,0,0)',
                      xaxis=dict(range=[X1 + 0.05, X0 - 0.05], visible=False),
                      yaxis=dict(range=[Y0 - 0.05, Y1 + 0.05], visible=False, scaleanchor='x'))
    st.plotly_chart(fig, width='stretch', key='skymap')
    st.caption(f'Hammer–Aitoff projection, {mlon} = 0 at the center and increasing to the left. '
               'Mean colors need at least two rows per pixel.')


# --- diagrams --------------------------------------------------------------------------------
def auto_range(xe, ye):
    r = run(f'SELECT approx_quantile({xe}, [0.001, 0.999]) AS qx, '
            f'approx_quantile({ye}, [0.001, 0.999]) AS qy FROM {FROM} WHERE {WHERE}').iloc[0]

    def pad(q):
        d = 0.02 * (q[1] - q[0])
        return [q[0] - d, q[1] + d]
    return pad(list(r.qx)), pad(list(r.qy))


def pick(label, default, key, options=None):
    options = options or QK
    return st.selectbox(label, options, options.index(default) if default in options else 0, key=key)


def density_plot(key, xdef, ydef, cdef):
    c1, c2, c3 = st.columns(3)
    with c1:
        xl = pick('x', xdef, key + 'x')
    with c2:
        yl = pick('y', ydef, key + 'y')
    copts = ['Count'] + [f'Mean {k}' for k in QK]
    with c3:
        cl = pick('Color', f'Mean {cdef}' if cdef else 'Count', key + 'c', copts)
    with st.expander('Plot options'):
        c1, c2 = st.columns(2)
        nb = c1.slider('Bins', 20, 300, 120, 10, key=key + 'nb')
        logc = c2.checkbox('Log color', True, key=key + 'log', disabled=cl != 'Count')
        rng = st.text_input('Ranges: xmin, xmax, ymin, ymax (blank = auto)', key=key + 'rng')
    xe, ye = Q[xl], Q[yl]
    try:
        (x0, x1), (y0, y1) = auto_range(xe, ye)
        if rng.strip():
            x0, x1, y0, y1 = [float(v) for v in rng.split(',')]
    except (ValueError, TypeError):
        st.warning('Could not determine ranges; enter them as four comma-separated numbers.')
        return
    if not (np.isfinite([x0, x1, y0, y1]).all() and x1 > x0 and y1 > y0):
        st.warning(f'No usable values of {xl} and {yl} in the selection.')
        return
    dx, dy = (x1 - x0) / nb, (y1 - y0) / nb
    ce = f', avg({Q[cl[5:]]}) AS cval, count({Q[cl[5:]]}) AS nc' if cl != 'Count' else ''
    b = run(f'SELECT least(floor(({xe} - {x0}) / {dx}), {nb - 1})::INT AS ix, '
            f'least(floor(({ye} - {y0}) / {dy}), {nb - 1})::INT AS iy, count(*) AS n {ce} '
            f'FROM {FROM} WHERE {WHERE} AND {xe} BETWEEN {x0} AND {x1} '
            f'AND {ye} BETWEEN {y0} AND {y1} GROUP BY ALL')
    z = np.full((nb, nb), np.nan)
    if cl == 'Count':
        z[b.iy, b.ix] = np.log10(b.n) if logc else b.n
        ztitle = 'log₁₀ N' if logc else 'N'
        zmin = zmax = None
    else:
        z[b.iy, b.ix] = np.where(b.nc >= 3, b.cval, np.nan)  # ≥3 rows for a mean
        ztitle = cl[5:]
        fin = z[np.isfinite(z)]
        zmin, zmax = (np.percentile(fin, [2, 98]) if fin.size else (None, None))
    xs, ys = x0 + dx * (np.arange(nb) + 0.5), y0 + dy * (np.arange(nb) + 0.5)
    fig = go.Figure(go.Heatmap(x=xs, y=ys, z=z, colorscale=SEQ_SCALE, zmin=zmin, zmax=zmax,
                               hoverongaps=False,
                               colorbar=dict(title=dict(text=ztitle, side='right'), thickness=12),
                               hovertemplate=f'{xl} %{{x:.4g}}<br>{yl} %{{y:.4g}}<br>'
                                             f'{ztitle} %{{z:.3g}}<extra></extra>'))
    fig.update_layout(height=520, margin=dict(l=10, r=10, t=10, b=10),
                      xaxis=dict(title=xl, autorange='reversed' if xl in REVERSED else True),
                      yaxis=dict(title=yl, autorange='reversed' if yl in REVERSED else True))
    st.plotly_chart(fig, width='stretch', key=key + 'fig')
    n_in = int(b.n.sum()) if len(b) else 0
    st.caption(f'{n_in:,} of {nrows:,} selected rows have both values in range.')


with tabs[1]:
    left, right = st.columns(2)
    with left:
        density_plot('d1', 'rv_teff', 'rv_logg', 'rv_feh')
    with right:
        density_plot('d2', 'J − Ks', 'hmag', None)


# --- histograms ------------------------------------------------------------------------------
with tabs[2]:
    c1, c2, c3, c4 = st.columns(4)
    with c1:
        hl = pick('Quantity', 'vrad', 'hq')
    nbh = c2.slider('Bins', 10, 200, 80, 5, key='hnb')
    split = c3.checkbox('Split by telescope', True, key='hsplit', disabled='telescope' not in COLSET)
    logy = c4.checkbox('Log y', False, key='hlog')
    hrng = st.text_input('Range: min, max (blank = auto)', key='hrng')
    he = Q[hl]
    (x0, x1), _ = auto_range(he, he)
    if hrng.strip():
        try:
            x0, x1 = [float(v) for v in hrng.split(',')]
        except ValueError:
            st.warning('Enter the range as two comma-separated numbers.')
    if not (np.isfinite([x0, x1]).all() and x1 > x0):
        st.warning(f'No usable values of {hl} in the selection.')
    else:
        dx = (x1 - x0) / nbh
        gexpr = 'telescope' if split and 'telescope' in COLSET else "'all'"
        h = run(f'SELECT least(floor(({he} - {x0}) / {dx}), {nbh - 1})::INT AS ib, {gexpr} AS g, '
                f'count(*) AS n FROM {FROM} WHERE {WHERE} AND {he} BETWEEN {x0} AND {x1} GROUP BY ALL')
        xs = x0 + dx * (np.arange(nbh) + 0.5)
        fig = go.Figure()
        for g in sorted(h.g.dropna().unique()):
            y = np.zeros(nbh)
            hh = h[h.g == g]
            y[hh.ib] = hh.n
            color = TEL_COLORS.get(g, SEQ[7] if g == 'all' else OTHER_COLOR)
            fig.add_trace(go.Bar(x=xs, y=y, name=g, width=dx,
                                 marker=dict(color=color, line=dict(width=0.5, color='rgba(255,255,255,0.9)')),
                                 hovertemplate=f'{g}<br>{hl} %{{x:.4g}}<br>N %{{y:,}}<extra></extra>'))
        fig.update_layout(barmode='stack', bargap=0, height=460, margin=dict(l=10, r=10, t=10, b=10),
                          legend=dict(orientation='h', y=1.02, yanchor='bottom', x=0),
                          xaxis=dict(title=hl), yaxis=dict(title='N', type='log' if logy else 'linear'))
        st.plotly_chart(fig, width='stretch', key='histfig')
        nn = run(f'SELECT count({he}) AS n, avg({he}) AS m, median({he}) AS med, stddev({he}) AS s '
                 f'FROM {FROM} WHERE {WHERE}').iloc[0]
        st.caption(f'{int(nn.n):,} non-null values · mean {fmt(nn.m)} · median {fmt(nn.med)} · '
                   f'σ {fmt(nn.s)} (over the whole selection, not only the plotted range).')


# --- flags ------------------------------------------------------------------------------------
with tabs[3]:
    prefixes = [p for p in FLAG_PREFIX[kind] if any(c.startswith(p + '_') for c in COLS)]
    if not prefixes:
        st.info('This table has no unpacked flag columns.')
    else:
        fp = st.radio('Flag column', prefixes, horizontal=True, key='flagcol',
                      format_func=str.upper) if len(prefixes) > 1 else prefixes[0]
        fl = FLAGS[FLAGS.name.map(lambda n: f'{fp}_{n.lower()}' in COLSET)].copy()
        sums = ', '.join(f'sum({fp}_{n.lower()}::INT) AS "{n}"' for n in fl.name)
        r = run(f'SELECT count(*) AS n, {sums} FROM {FROM} WHERE {WHERE}').iloc[0]
        fl['rows'] = [int(r[n] or 0) for n in fl.name]
        fl['fraction'] = fl.rows / max(int(r.n), 1)
        fl['level'] = fl.level.map({1: 'BAD', 0: 'info/warn'})
        left, right = st.columns([3, 2])
        figf = go.Figure(go.Bar(y=fl.name, x=fl.fraction, orientation='h',
                                marker=dict(color=[SEQ[11] if lv == 'BAD' else SEQ[5] for lv in fl.level]),
                                customdata=fl.rows,
                                hovertemplate='%{y}<br>%{x:.2%} (%{customdata:,} rows)<extra></extra>'))
        figf.update_layout(height=max(300, 22 * len(fl)), margin=dict(l=10, r=10, t=30, b=10),
                           title=dict(text=f'Fraction of selected rows with each {fp.upper()} bit set '
                                           '(dark = BAD bits)', font=dict(size=14)),
                           yaxis=dict(autorange='reversed'), xaxis=dict(tickformat='.0%'))
        left.plotly_chart(figf, width='stretch', key='flagfig')
        right.dataframe(fl[['bit', 'name', 'level', 'rows', 'fraction', 'description']],
                        hide_index=True, width='stretch', height=max(300, 22 * len(fl)),
                        column_config={'fraction': st.column_config.ProgressColumn(
                            'fraction', format='%.3f', min_value=0, max_value=1)})
        st.markdown('**Where flagged rows sit**')
        c1, c2 = st.columns(2)
        fbit = c1.selectbox('Bit', fl.name.tolist(), key='fbit')
        with c2:
            fq = pick('Versus', 'snr', 'fq')
        fe = Q[fq]
        (x0, x1), _ = auto_range(fe, fe)
        if np.isfinite([x0, x1]).all() and x1 > x0:
            nbf = 60
            dx = (x1 - x0) / nbf
            t = run(f'SELECT least(floor(({fe} - {x0}) / {dx}), {nbf - 1})::INT AS ib, count(*) AS n, '
                    f'sum({fp}_{fbit.lower()}::INT) AS k FROM {FROM} WHERE {WHERE} '
                    f'AND {fe} BETWEEN {x0} AND {x1} GROUP BY ALL ORDER BY ib')
            xs = x0 + dx * (t.ib + 0.5)
            figb = go.Figure(go.Scatter(x=xs, y=t.k / t.n, mode='lines+markers', line=dict(color=SEQ[9]),
                                        customdata=np.c_[t.k, t.n],
                                        hovertemplate=f'{fq} %{{x:.4g}}<br>%{{y:.1%}} flagged '
                                                      '(%{customdata[0]:,} of %{customdata[1]:,})<extra></extra>'))
            figb.update_layout(height=320, margin=dict(l=10, r=10, t=10, b=10),
                               xaxis=dict(title=fq), yaxis=dict(title=f'fraction with {fbit}',
                                                                tickformat='.0%', rangemode='tozero'))
            st.plotly_chart(figb, width='stretch', key='flagvs')


# --- stars & spectra ---------------------------------------------------------------------------
def spectrum_url(uri):
    """SAS URL of an apStar/apVisit file. Some DRP rows have a clipped uri ('m/apogee/...'
    instead of 'apogee/...'), so the path is taken from 'apogee/spectro/' on."""
    uri = uri.lstrip('/')
    i = uri.find('apogee/spectro/')
    return SAS_URL + (uri[i:] if i > 0 else uri)


def plot_spectrum(data, uri):
    """Plot an apStar (combined spectrum) or apVisit (three chips) file."""
    with fits.open(io.BytesIO(data)) as h:
        if 'apStar' in uri:
            flux = h[1].data
            flux = flux[0] if flux.ndim == 2 else flux
            hd = h[1].header
            wave = 10 ** (hd['CRVAL1'] + hd['CDELT1'] * np.arange(len(flux)))
            segs = [(wave, flux)]
        else:  # apVisit: HDU1 flux (3, npix), HDU4 wavelength (3, npix)
            flux, wave = h[1].data, h[4].data
            segs = [(wave[i], flux[i]) for i in range(flux.shape[0])]
        # FITS data are big-endian; Plotly's JSON encoder needs native-order float arrays
        segs = [(np.asarray(w, dtype=np.float64), np.asarray(f, dtype=np.float64))
                for w, f in segs]
    fig = go.Figure()
    for w, f in segs:
        f = np.where(f > 0, f, np.nan)
        o = np.argsort(w)
        fig.add_trace(go.Scattergl(x=w[o], y=f[o], mode='lines', line=dict(color=SEQ[10], width=1),
                                   showlegend=False, hovertemplate='%{x:.2f} Å<br>%{y:.4g}<extra></extra>'))
    allf = np.concatenate([s[1] for s in segs])
    allf = allf[np.isfinite(allf) & (allf > 0)]
    ylo, yhi = (np.percentile(allf, [0.5, 99.5]) if allf.size else (0, 1))
    fig.update_layout(height=340, margin=dict(l=10, r=10, t=10, b=10),
                      xaxis=dict(title='wavelength (Å, vacuum)'),
                      yaxis=dict(title='flux', range=[0.9 * ylo, 1.1 * yhi]))
    return fig


with tabs[4]:
    TABLE_COLS = [c for c in DEFAULT_EXPORT[kind] if c in COLSET]
    c1, c2, c3 = st.columns([2, 1, 1])
    sortc = c1.selectbox('Sort by', ['(file order)'] + PLAIN, key='tsort')
    desc = c2.checkbox('Descending', True, key='tdesc')
    nshow = c3.select_slider('Rows', [100, 500, 1000, 5000], 500, key='tn')
    order = f'ORDER BY {sortc} {"DESC" if desc else "ASC"} NULLS LAST' if sortc != '(file order)' else ''
    tbl = run(f"SELECT {', '.join(TABLE_COLS)} FROM {FROM} WHERE {WHERE} {order} LIMIT {nshow}")
    st.caption(f'Showing {len(tbl):,} of {nrows:,} selected rows. Click a row to see the star.')
    ev = st.dataframe(tbl, hide_index=True, width='stretch', height=320, key='startable',
                      on_select='rerun', selection_mode='single-row',
                      column_config={'uri': None} if 'uri' in TABLE_COLS else None)
    rows = ev.selection.rows if ev and ev.selection else []
    typed = st.text_input('…or type an APOGEE ID (used when no row is selected)', key='starid').strip()
    star = tbl.apogee_id.iloc[rows[0]] if rows else (typed or None)

    if star:
        st.subheader(star)
        astar = table_file(version, 'allstar')
        avisit = table_file(version, 'allvisit')
        srows = run(f'SELECT * FROM read_parquet({sql_str(astar)}) WHERE apogee_id = {sql_str(star)}') \
            if exists(astar) else pd.DataFrame()
        vrows = run(f'SELECT * FROM read_parquet({sql_str(avisit)}) WHERE apogee_id = {sql_str(star)} '
                    'ORDER BY mjd') if exists(avisit) else pd.DataFrame()
        if srows.empty and vrows.empty:
            st.info(f'{star} is not in version {version}.')
        if not srows.empty:
            keep = [c for c in srows.columns if not c.startswith(('starflag_', 'andflag_'))]
            st.markdown('**allStar**')
            st.dataframe(srows[keep], hide_index=True, width='stretch')
        if not vrows.empty:
            keep = [c for c in vrows.columns if not c.startswith('visitflag_')]
            st.markdown(f'**allVisit** ({len(vrows)} visits)')
            st.dataframe(vrows[keep], hide_index=True, width='stretch', height=220)
            if {'mjd', 'vrad'} <= set(vrows.columns):
                figv = go.Figure()
                for tel, g in vrows.groupby('telescope') if 'telescope' in vrows else [('all', vrows)]:
                    err = g['vrelerr'] if 'vrelerr' in g else None
                    figv.add_trace(go.Scatter(x=g.mjd, y=g.vrad, mode='markers', name=tel,
                                              marker=dict(color=TEL_COLORS.get(tel, OTHER_COLOR), size=8),
                                              error_y=dict(array=err, visible=err is not None),
                                              hovertemplate='MJD %{x}<br>vrad %{y:.2f} km/s<extra></extra>'))
                if not srows.empty and 'vrad' in srows:
                    for _, r in srows.iterrows():
                        if pd.notna(r.vrad):
                            figv.add_hline(y=r.vrad, line=dict(color=TEL_COLORS.get(r.get('telescope'), OTHER_COLOR),
                                                               dash='dot', width=1))
                figv.update_layout(height=280, margin=dict(l=10, r=10, t=10, b=10),
                                   legend=dict(orientation='h', y=1.02, yanchor='bottom', x=0),
                                   xaxis=dict(title='MJD'), yaxis=dict(title='vrad (km/s)'))
                st.plotly_chart(figv, width='stretch', key='rvcurve')
                st.caption('Dotted lines: the combined allStar vrad.')

        # spectra
        files = []
        if not srows.empty and 'uri' in srows:
            files += [(f"apStar · {r.get('telescope', '')}", r.uri) for _, r in srows.iterrows() if r.uri]
        if not vrows.empty and 'uri' in vrows:
            files += [(f"apVisit · {r.get('telescope', '')} MJD {r.get('mjd', '')} fiber {r.get('fiberid', '')}", r.uri)
                      for _, r in vrows.iterrows() if r.uri]
        if files:
            st.markdown('**Spectra** (read from the SAS)')
            lab = st.selectbox('File', [f[0] for f in files], key='specfile')
            uri = dict(files)[lab]
            url = spectrum_url(uri)
            st.caption(url)
            if not sas_access():
                st.info('Log in to the SAS in the sidebar to view and download spectra.')
            elif st.toggle('Show spectrum', key='specshow'):
                try:
                    data = fetch_file(url)
                    st.plotly_chart(plot_spectrum(data, uri), width='stretch', key='specfig')
                    st.download_button(f'Download {os.path.basename(uri)} ({len(data) / 1e6:.1f} MB)',
                                       data, os.path.basename(uri), 'application/fits')
                except (requests.RequestException, OSError, KeyError, IndexError, PermissionError) as e:
                    st.error(f'Could not read {url}: {e}')


# --- export ----------------------------------------------------------------------------------
def selection_sql():
    """Self-contained DuckDB SQL reproducing the current selection."""
    return f"SELECT *\nFROM read_parquet('{PATH}')\nWHERE {WHERE}"


with tabs[5]:
    st.subheader(f'Download the selected {kind_label} rows')
    cols = st.multiselect('Columns', COLS, default=[c for c in DEFAULT_EXPORT[kind] if c in COLSET],
                          help='The unpacked flag-bit columns are listed after the catalog columns.')
    c1, c2 = st.columns([1, 3])
    ffmt = c1.radio('Format', ['CSV', 'Parquet'], horizontal=True)
    c2.caption(f'{nrows:,} rows pass the cuts; downloads are limited to {EXPORT_LIMIT:,} rows '
               '(use the SQL below for more).')
    # Prepared downloads stay in the session until the selection changes, so clicking
    # another button (which reruns the script) doesn't throw them away.
    prepared = st.session_state.setdefault('prepared', {})
    if prepared.get('key') != (PATH, WHERE):
        prepared.clear()
        prepared['key'] = (PATH, WHERE)
    if st.button('Prepare file', disabled=not cols):
        df = connection().cursor().execute(
            f"SELECT {', '.join(cols)} FROM {FROM} WHERE {WHERE} LIMIT {EXPORT_LIMIT}").df()
        if ffmt == 'CSV':
            data, mime, ext = df.to_csv(index=False).encode(), 'text/csv', 'csv'
        else:
            buf = io.BytesIO()
            df.to_parquet(buf, index=False)
            data, mime, ext = buf.getvalue(), 'application/octet-stream', 'parquet'
        prepared['table'] = (f'Download {len(df):,} rows ({len(data) / 1e6:.1f} MB)', data,
                             f'{kind}-{version}_selection.{ext}', mime)
    if 'table' in prepared:
        st.download_button(*prepared['table'], key='dl_table')

    st.subheader('Spectra for the selection')
    if 'uri' in COLSET:
        what = 'apStar' if kind == 'allstar' else 'apVisit'
        st.caption(f'The {what} files of the selected rows, from {SAS_URL}. The URL list works with '
                   'wget (it asks for your SAS password); the zip is built here, up to '
                   f'{ZIP_LIMIT} files.')
        c1, c2 = st.columns(2)
        if c1.button('Prepare URL list'):
            u = connection().cursor().execute(
                f'SELECT uri FROM {FROM} WHERE {WHERE} AND uri IS NOT NULL LIMIT {EXPORT_LIMIT}').df()
            txt = '\n'.join(spectrum_url(x) for x in u.uri) + '\n'
            prepared['urls'] = (f'Download {len(u):,} URLs', txt, f'{what}-{version}_urls.txt',
                                'text/plain')
        if c2.button(f'Prepare zip (first {ZIP_LIMIT})', disabled=not sas_access(),
                     help=None if sas_access() else 'Log in to the SAS first.'):
            u = connection().cursor().execute(
                f'SELECT uri FROM {FROM} WHERE {WHERE} AND uri IS NOT NULL LIMIT {ZIP_LIMIT}').df()
            buf = io.BytesIO()
            bad = []
            prog = c2.progress(0.0)
            with zipfile.ZipFile(buf, 'w', zipfile.ZIP_STORED) as zf:
                for i, x in enumerate(u.uri):
                    try:
                        zf.writestr(os.path.basename(x), fetch_file(spectrum_url(x)))
                    except (requests.RequestException, PermissionError):
                        bad.append(x)
                    prog.progress((i + 1) / len(u))
            prog.empty()
            prepared['zip'] = (f'Download zip ({len(u) - len(bad)} files, {buf.tell() / 1e6:.1f} MB)',
                               buf.getvalue(), f'{what}-{version}.zip', 'application/zip')
            prepared['zipbad'] = bad
        if 'urls' in prepared:
            c1.download_button(*prepared['urls'], key='dl_urls')
        if 'zip' in prepared:
            c2.download_button(*prepared['zip'], key='dl_zip')
            bad = prepared.get('zipbad')
            if bad:
                c2.warning(f'{len(bad)} files could not be read: ' +
                           ', '.join(map(os.path.basename, bad[:5])) + (' …' if len(bad) > 5 else ''))
        if 'urls' in prepared:
            st.code(f'wget --user YOUR_SDSS_USERNAME --ask-password -x -nH -i {what}-{version}_urls.txt',
                    language='bash', wrap_lines=True)

    st.subheader('Use this selection in Python')
    auth_note = ''
    if REMOTE:
        host = urlparse(DATA)
        auth_note = ("con.sql(\"CREATE SECRET sas (TYPE http, SCOPE '" + f'{host.scheme}://{host.netloc}' +
                     "', EXTRA_HTTP_HEADERS MAP {'Authorization': 'Basic ' || "
                     "to_base64(encode('USER:PASSWORD'))})\")\n")
    st.code('import duckdb\n\ncon = duckdb.connect()\n' + auth_note + 'sql = """\n' + selection_sql() +
            '\n"""\ndf = con.sql(sql).df()   # pandas DataFrame', language='python',
            wrap_lines=True)
    st.caption('Flag bits are BOOLEAN columns named <flag>_<bit>, e.g. starflag_rv_fail; '
               f'the bit table is {version_dir(version)}/flags.csv.')


# --- SQL ---------------------------------------------------------------------------------------
if ALLOW_SQL:
    with tabs[6]:
        st.caption('DuckDB SQL. Views: `allstar` and `allvisit` for the selected version. '
                   '`{sel}` is replaced by the current sidebar selection. Results show at most '
                   '10,000 rows.')
        default_sql = ('-- RV-variable candidates: large vscatter with several good visits\n'
                       'SELECT apogee_id, telescope, nvisits, vrad, vscatter, snr, rv_teff, rv_logg\n'
                       'FROM allstar\nWHERE ngoodrvs >= 3 AND vscatter > 10 AND NOT starflag_rv_fail\n'
                       'ORDER BY vscatter DESC\nLIMIT 200')
        sql = st.text_area('Query', default_sql, height=180)
        if st.button('Run query'):
            con = connection().cursor()
            for k in ('allstar', 'allvisit'):
                p = table_file(version, k)
                if exists(p):
                    con.execute(f'CREATE OR REPLACE TEMP VIEW {k} AS SELECT * FROM read_parquet({sql_str(p)})')
            q = sql.replace('{sel}', f'(SELECT * FROM {FROM} WHERE {WHERE})')
            try:
                res = con.execute(q).df()
                st.write(f'{len(res):,} rows')
                st.dataframe(res.head(10_000), width='stretch')
                st.download_button('Download result (CSV)', res.to_csv(index=False),
                                   'apogee_query.csv', 'text/csv')
            except duckdb.Error as e:
                st.error(str(e))
