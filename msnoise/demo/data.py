"""Test data and reference CCFs of the benchmarks."""
import os


__all__ = ["REGISTRY", "fetch_testdata", "reference_ccf", "build_reference_ccf",
           "synthetic_noise_levels", "synthetic_azimuths", "synthetic_hv_azimuths",
           "REFERENCE_FILE", "RIDGECREST", "fetch_ridgecrest", "fetch_doc_data",
           "prefetch_doc_data", "DOC_DATA_VERSION"]

VERSION = "1.1"
BASE_URL = "https://github.com/ROBelgium/msnoise-testdata/raw/{version}/"
REFERENCE_FILE = os.path.join(os.path.dirname(__file__), "reference_ccf.nc")

#: release of ROBelgium/msnoise-testdata with the data of the documentation
#: notebooks (Ridgecrest day files, mirrors of MRP result levels)
DOC_DATA_VERSION = "doc-data-1"
DOC_DATA_URL = ("https://github.com/ROBelgium/msnoise-testdata/releases/download/"
                f"{DOC_DATA_VERSION}/")
#: days and channel of the Ridgecrest records in the doc data
RIDGECREST_DOC = ("2019-06-20", "2019-08-10", "BHZ")

#: sha256 of every file of the test datasets
REGISTRY = {
    "3C/data/2014/PF/CSS/HHE.D/PF.CSS.00.HHE.D.2014.171":
        "1b69947c3481db5145864dcba33bf9f846ceff50ede2b0a66df00696a5d589f1",
    "3C/data/2014/PF/CSS/HHE.D/PF.CSS.00.HHE.D.2014.172":
        "4b1d1095337f9294180aad9b1ba3fdee40a472b34360ebd8b2f4b4e3b474754e",
    "3C/data/2014/PF/CSS/HHE.D/PF.CSS.00.HHE.D.2014.173":
        "cc8568adca6a6bdbc4d12fd8e6c5cfdaf10a0a7c98743262de4544114b30674e",
    "3C/data/2014/PF/CSS/HHN.D/PF.CSS.00.HHN.D.2014.171":
        "a0bf6049eb9608b0207308ed02ad555fad2071a1ca2a5415196d084af88d13b8",
    "3C/data/2014/PF/CSS/HHN.D/PF.CSS.00.HHN.D.2014.172":
        "d263f8eb19f4aa658eda893206c2affe8c665986e810fec20d7298d00c742661",
    "3C/data/2014/PF/CSS/HHN.D/PF.CSS.00.HHN.D.2014.173":
        "5bd1a4836933fa65d832fde70a05ab9f58d0cc763bd01e9cca4e3d059531a32e",
    "3C/data/2014/PF/CSS/HHZ.D/PF.CSS.00.HHZ.D.2014.171":
        "de8a962960517f1a3cff9142104c764a4811d9cd3a13754a2af3550fbc50d25c",
    "3C/data/2014/PF/CSS/HHZ.D/PF.CSS.00.HHZ.D.2014.172":
        "5a4b3da58b63264d5b8458b2e7730c6e15a4594903230e337b0a9064a24f7653",
    "3C/data/2014/PF/CSS/HHZ.D/PF.CSS.00.HHZ.D.2014.173":
        "872c7d54bedd34090b58812e39ff6404e537eb67f45cbc55c22dc1515fe49e53",
    "3C/data/2014/PF/FJS/HHE.D/PF.FJS.00.HHE.D.2014.171":
        "632273b8ae6f9f4a3905f3fc80e35a0d76b875aa04d47ce232ab9a2370fdf41b",
    "3C/data/2014/PF/FJS/HHE.D/PF.FJS.00.HHE.D.2014.172":
        "7177a0df3527282a9c0b701464799210ea9a58bbc9e9062d5da6297a4a25106b",
    "3C/data/2014/PF/FJS/HHE.D/PF.FJS.00.HHE.D.2014.173":
        "c5e1e5281fe6a9b6c3dead4d59ac0188b6b09341390cb5f1455cb74541b39dd5",
    "3C/data/2014/PF/FJS/HHN.D/PF.FJS.00.HHN.D.2014.171":
        "18f4de5676d9a2dd80dcf6a13b2d5e1c97d6d8901ca13fe9f623f1c2854e367b",
    "3C/data/2014/PF/FJS/HHN.D/PF.FJS.00.HHN.D.2014.172":
        "c1fcf39d2525d75cf53351e9d078a963a1680fd0d06eab01d7ada90a384b9c8e",
    "3C/data/2014/PF/FJS/HHN.D/PF.FJS.00.HHN.D.2014.173":
        "d185706cd11e55b3da1e9521204662da6a4f1b7f81cfed6f26e4ad626caad7e1",
    "3C/data/2014/PF/FJS/HHZ.D/PF.FJS.00.HHZ.D.2014.171":
        "47f4824f36601b2a569d75054390d539c58bf65ff39749bb9d27cc89991e6925",
    "3C/data/2014/PF/FJS/HHZ.D/PF.FJS.00.HHZ.D.2014.172":
        "1d91a2d1b176874d1f8cc6cf6087efe1bd743f93f16e9196cdb10c6d2befcdc0",
    "3C/data/2014/PF/FJS/HHZ.D/PF.FJS.00.HHZ.D.2014.173":
        "6bb3edb2be3b9a5907659345963464f3a22849be0b022475e57596b719f53a97",
    "3C/data/2014/PF/FOR/HHE.D/PF.FOR.00.HHE.D.2014.171":
        "ca32402b36c0ec04199e6fb317a64378a71a99b71c72c091ffc47eec0da6f7aa",
    "3C/data/2014/PF/FOR/HHE.D/PF.FOR.00.HHE.D.2014.172":
        "aed64ca298be9421887cbdd934078a71ced5806263f72f9f06eabf59aae6b18b",
    "3C/data/2014/PF/FOR/HHE.D/PF.FOR.00.HHE.D.2014.173":
        "f29e3e09f3b2b15215f976ef4dea35379b87a01a46dd335e46f29a40a29d2601",
    "3C/data/2014/PF/FOR/HHN.D/PF.FOR.00.HHN.D.2014.171":
        "553b67513dcc3a48a746adff68c59952d7af3b347c2bd6f91d62987c18ed05d6",
    "3C/data/2014/PF/FOR/HHN.D/PF.FOR.00.HHN.D.2014.172":
        "02bd07cf33bf8f778361de21f9354a1c3f8c51fb488b2fbefb34d53e0a33b312",
    "3C/data/2014/PF/FOR/HHN.D/PF.FOR.00.HHN.D.2014.173":
        "b4e9fe2719318f777414b7cc743da0e16e4abdb77c0d5b40ac0368516fbbb11a",
    "3C/data/2014/PF/FOR/HHZ.D/PF.FOR.00.HHZ.D.2014.171":
        "7d09f218e287b9fe5659e23ff10dfa50669ad10d4162ac804d56e528e61eb3b1",
    "3C/data/2014/PF/FOR/HHZ.D/PF.FOR.00.HHZ.D.2014.172":
        "d3707d62eb45bba1400b38c808aaf8a90477cb8be036eee77aadfb613afbadd9",
    "3C/data/2014/PF/FOR/HHZ.D/PF.FOR.00.HHZ.D.2014.173":
        "3e15cc7b49c0315fea44e52b848db1dffd65dca6a879cec4e0a2fe8ce8a90f1d",
    "3C/resp/PF.CSS.xml":
        "992dcdde5937c40f956d78b2264fb5b11b19dbe30ecf398434aba9af836db540",
    "3C/resp/PF.FJS.xml":
        "13d12cb5b46c9bce3b8aad08e89e6216c161d21f84ea213d7bec48e03cb39eca",
    "3C/resp/PF.FOR.xml":
        "257474d734adb13a8d64878119aad14c0e3121a4054a2f8e52dbf81983ec5284",
    "classic/data/2010/UV05/HHZ.D/YA.UV05.00.HHZ.D.2010.244":
        "17034091285d485f7c2d4797f435228c408d6940db943be63f1769ec09854f4f",
    "classic/data/2010/UV06/HHZ.D/YA.UV06.00.HHZ.D.2010.244":
        "51bfd1e735696e83ee6dba136c9e740c59120fac9f74b386eac75062eb9ca382",
    "classic/data/2010/UV10/HHZ.D/YA.UV10.00.HHZ.D.2010.244":
        "530cc7f4a57fe69a8a5cedeb18e64773055c146e4ae4676012f6618dd0c92e82",
    "classic/extra/DATA.RESIF_Jun_10,14_21_05_20264.RESIF":
        "95a6d007132fc41b6107d258aeee1170614d234cdd3eb4a6d5652e4661a6adcd",
    "classic/extra/stations.csv":
        "057152c2823c5457bce879146d78984af422973ab313e1d1cd8baaa7f7a1d6b3",
    "classic/extra/test_inventory.xml":
        "48bf3261a9c23f1782e452583306b73643a4d7f205df4338e5525df3c06eccb9",
}


def _pooch():
    import pooch
    return pooch.create(path=pooch.os_cache("msnoise-testdata"), base_url=BASE_URL,
                        version=VERSION, version_dev="main", registry=REGISTRY,
                        env="MSNOISE_DATA_DIR")


def fetch_testdata(name="3C"):
    """Download (once) a test dataset; returns ``(data_folder, extra_folder)``.

    :param name: ``"classic"`` or ``"3C"``.
    :returns: the waveform folder (``…/data``) and the folder with the
        responses / station files (``…/resp`` or ``…/extra``).
    """
    if name not in ("classic", "3C"):
        raise ValueError("name must be 'classic' or '3C'")
    p = _pooch()
    for fn in REGISTRY:
        if fn.startswith(name + "/"):
            p.fetch(fn)
    base = os.path.join(str(p.abspath), name)
    return (os.path.join(base, "data"),
            os.path.join(base, "resp" if name == "3C" else "extra"))


#: what :func:`build_reference_ccf` stores (name → (pair, component))
REFERENCE_PAIRS = {"CC": ("PF.FJS.00", "PF.FOR.00", "ZZ"),
                   "AC": ("PF.FOR.00", "PF.FOR.00", "ZZ")}


def build_reference_ccf(workdir, out=None, freqmin=0.1, freqmax=1.0,
                        folders=None):
    """Rebuild :data:`REFERENCE_FILE` from the 3C test data with MSNoise.

    Creates a project on the 3C data (2014-06-20 to 06-22, default
    parameters except the filter band and the single-station components),
    runs the workflow up to the reference stack, and stores the ZZ reference
    of one station pair (CC) and of one auto-correlation (AC) in a NetCDF
    file with the parameters in its attributes.

    :param workdir: scratch folder for the project.
    :param out: output file (default: :data:`REFERENCE_FILE`).
    :param folders: ``(data, resp)`` folders of the 3C data if already on
        disk (default: :func:`fetch_testdata`).
    :returns: the output path.
    """
    import glob
    import xarray as xr
    from ..project import MSNoiseProject
    import msnoise
    data, resp = folders or fetch_testdata("3C")
    p = MSNoiseProject.create(
        workdir, data, structure="SDS",
        stationxml=sorted(glob.glob(os.path.join(resp, "*.xml"))),
        startdate="2014-06-20", enddate="2014-06-22", overwrite=True,
        config={"filter.freqmin": freqmin, "filter.freqmax": freqmax,
                "filter.AC": "Y",
                "cc.components_to_compute": "ZZ",
                "cc.components_to_compute_single_station": "ZZ"})
    p.run("utils", "run-workflow", "--until", "refstack")
    out = out or REFERENCE_FILE
    ds = xr.Dataset()
    for name, (a, b, comp) in REFERENCE_PAIRS.items():
        fn = glob.glob(os.path.join(p.project_dir, "OUTPUT", "**", "_output",
                                    "REF", comp, f"{a}_{b}.nc"), recursive=True)
        if not fn:
            raise RuntimeError(f"no reference for {a}:{b} {comp} in {p.project_dir}")
        ref = xr.load_dataset(fn[0])["REF"].astype("float64")
        ds[name] = (ref / float(abs(ref).max())).astype("float32")
    ds.attrs.update({
        "description": "MSNoise reference stacks of the 3C test data "
                       "(PF, 2014-06-20 to 06-22), ZZ",
        "CC": "%s:%s" % REFERENCE_PAIRS["CC"][:2],
        "AC": "%s:%s" % REFERENCE_PAIRS["AC"][:2],
        "filter_band_hz": f"{freqmin}-{freqmax}",
        "built_with": f"msnoise {getattr(msnoise, '__version__', '?')}, "
                      "msnoise.demo.data.build_reference_ccf",
    })
    ds.to_netcdf(out)
    return out


def reference_ccf(kind="CC"):
    """A real reference cross-correlation (shipped with MSNoise).

    :param kind: ``"CC"`` (station pair PF.FJS:PF.FOR, ZZ) or ``"AC"``
        (auto-correlation PF.FOR, ZZ); 0.1–1 Hz, 20 Hz, ±120 s; normalised to
        a maximum of 1.
    :returns: ``(data, taxis)`` numpy arrays; the attributes of the file
        (provenance) are in ``reference_ccf.attrs`` of the Dataset returned
        by ``xarray.load_dataset(REFERENCE_FILE)``.
    """
    import xarray as xr
    ds = xr.load_dataset(REFERENCE_FILE)
    da = ds[kind]
    return da.values.astype(float), da["taxis"].values.astype(float)


#: Ridgecrest stations of the tutorials: code → (longitude, latitude)
RIDGECREST = {"CI.JRC2": (-117.80885, 35.98249), "CI.TOW2": (-117.76488, 35.80856)}


def fetch_ridgecrest(start, end, stations=None, channel="BHZ", sds=None,
                     client="SCEDC", source="auto"):
    """Download (once) day files of Ridgecrest records into an SDS archive.

    The archive is shared by all the notebooks: ``MSNOISE_RC_SDS`` if set,
    else ``<MSNOISE_NB_WORK or the temporary folder>/msnoise_nb_ridgecrest/SDS``.
    Days already on disk are not downloaded again.

    :param start: first day (``"2019-06-20"``, a date or a timestamp).
    :param end: last day, included.
    :param stations: ``NET.STA`` codes (default: :data:`RIDGECREST`).
    :param channel: channel code, e.g. ``"BHZ"`` (``"BH?"`` for 3 components).
    :param sds: archive folder (default above).
    :param source: ``"auto"``: days inside the documentation data
        (:func:`fetch_doc_data`, BHZ, 2019-06-20 to 2019-08-10) come from it,
        the others from *client*; ``"fdsn"``: always from *client* (as with
        your own data); ``"doc"``: from the documentation data only.
    :returns: the SDS folder.
    """
    import warnings
    import pandas as pd
    from obspy import UTCDateTime
    sds = _rc_sds(sds)
    d0, d1, ch = RIDGECREST_DOC
    inside = (channel == ch and set(stations or RIDGECREST) <= set(RIDGECREST)
              and pd.Timestamp(start) >= pd.Timestamp(d0)
              and pd.Timestamp(end) <= pd.Timestamp(d1))
    if source in ("auto", "doc") and inside:
        try:
            fetch_doc_data("ridgecrest", sds)
        except Exception as e:  # noqa: BLE001 - fall back to the data centre
            if source == "doc":
                raise
            warnings.warn(f"documentation data not available ({e}): downloading from "
                          f"{client}", stacklevel=2)
    elif source == "doc":
        raise ValueError("fetch_ridgecrest: these days/stations/channel are not in the "
                         "documentation data")
    cl = None
    for code in (stations or RIDGECREST):
        net, sta = code.split(".")
        for day in pd.date_range(pd.Timestamp(start).normalize(),
                                 pd.Timestamp(end).normalize()):
            u = UTCDateTime(day.strftime("%Y-%m-%d"))
            folder = f"{sds}/{u.year}/{net}/{sta}"
            if "?" not in channel and "*" not in channel:
                done = (f"{folder}/{channel}.D/{net}.{sta}..{channel}.D."
                        f"{u.year}.{u.julday:03d}")
            else:
                done = os.path.join(folder, f".{channel.replace('?', '_')}"
                                            f".{u.year}.{u.julday:03d}")
            if os.path.exists(done):
                continue
            if cl is None:
                from obspy.clients.fdsn import Client
                cl = Client(client, timeout=120)
            st = cl.get_waveforms(net, sta, "*", channel, u, u + 86400)
            for c in sorted({tr.stats.channel for tr in st}):
                sub = st.select(channel=c)
                loc = sub[0].stats.location
                path = (f"{folder}/{c}.D/{net}.{sta}.{loc}.{c}.D."
                        f"{u.year}.{u.julday:03d}")
                os.makedirs(os.path.dirname(path), exist_ok=True)
                sub.write(path, format="MSEED")
            if ("?" in channel or "*" in channel) and not os.path.exists(done):
                open(done, "w").close()   # marker: this day was fetched
    return sds


def _doc_cache():
    import pooch
    return os.path.join(str(pooch.os_cache("msnoise-docdata")), DOC_DATA_VERSION)


def _doc_files():
    """``{asset: sha256}`` of the doc-data release (its SHA256SUMS, cached)."""
    import pooch
    sums = pooch.retrieve(DOC_DATA_URL + "SHA256SUMS", known_hash=None,
                          path=_doc_cache(), fname="SHA256SUMS", progressbar=False)
    out = {}
    with open(sums) as f:
        for line in f:
            if line.strip():
                h, name = line.split()
                out[name] = h
    return out


def _doc_asset(name, files):
    import pooch
    return pooch.retrieve(DOC_DATA_URL + name, known_hash=f"sha256:{files[name]}",
                          path=_doc_cache(), fname=name, progressbar=False)


def fetch_doc_data(name, dest=None):
    """Download (once) a data set of the documentation notebooks.

    This is a shortcut for the documentation: the data come from a release of
    ``ROBelgium/msnoise-testdata`` (:data:`DOC_DATA_VERSION`, sha256-checked),
    not from the data centres. With your own data, configure a data source
    (an SDS archive, or FDSN / EIDA: :doc:`/workflow_000/0000_intro`) instead.

    :param name: ``"ridgecrest"``: the SDS day files of :data:`RIDGECREST`
        (BHZ, 2019-06-20 to 2019-08-10, from SCEDC), extracted into *dest*
        (default: as :func:`fetch_ridgecrest`); ``"mrp"``: the MSNoise
        Reproducible Papers result levels used by the notebooks, put in the
        MRP cache (:class:`msnoise.papers.MRP` then does not download them).
    :returns: the SDS folder (``"ridgecrest"``) or the MRP cache folder.
    """
    import tarfile
    files = _doc_files()
    if name == "ridgecrest":
        sds = _rc_sds(dest)
        for asset in sorted(f for f in files if f.startswith("ridgecrest_")):
            with tarfile.open(_doc_asset(asset, files)) as tar:
                todo = [m for m in tar.getmembers() if m.isfile()
                        and not os.path.exists(os.path.join(sds, m.name))]
                if todo:
                    tar.extractall(sds, members=todo, filter="data")
        return sds
    if name == "mrp":
        import shutil
        import platformdirs
        cache = dest or platformdirs.user_cache_dir("msnoise-mrp")
        for asset in sorted(f for f in files if f.startswith("mrp__")):
            _, paper, fname = asset.split("__")
            target = os.path.join(cache, paper, fname)
            if not os.path.exists(target):
                os.makedirs(os.path.dirname(target), exist_ok=True)
                shutil.copyfile(_doc_asset(asset, files), target)
        return cache
    raise ValueError(f"fetch_doc_data: unknown data set {name!r} (ridgecrest, mrp)")


def prefetch_doc_data():
    """Fetch all the doc data before the notebooks run.

    Failures are warnings: the notebooks then download from the data centres.
    """
    import warnings
    for name in ("ridgecrest", "mrp"):
        try:
            fetch_doc_data(name)
        except Exception as e:  # noqa: BLE001 - optional shortcut
            warnings.warn(f"doc data {name!r} not available ({e}); the notebooks will "
                          "download from the data centres", stacklevel=2)


def _rc_sds(sds=None):
    import tempfile
    if sds is None:
        sds = os.environ.get("MSNOISE_RC_SDS") or os.path.join(
            os.environ.get("MSNOISE_NB_WORK", tempfile.gettempdir()),
            "msnoise_nb_ridgecrest", "SDS")
    return sds


def synthetic_noise_levels(start="2020-01-06", end="2020-06-28", freq="30min",
                           lockdown="2020-03-16", lockdown_factor=0.55,
                           holiday="2020-04-13", gap=("2020-02-10", "2020-02-14"),
                           trend_per_year=0.1, tide=0.03, seed=0):
    """A synthetic noise level (ground displacement RMS, m) with known cycles.

    Cultural noise of an urban station, in local time: a night floor, a daytime
    level 3× higher on weekdays and 2× on weekends, a morning and an evening
    peak; after *lockdown* the daytime excess is multiplied by
    *lockdown_factor*; *holiday* (a Monday) is a Sunday; no data in *gap*; a
    slow relative *trend_per_year*; a semi-diurnal (M2, 12.42 h) modulation of
    relative amplitude *tide*; log-normal scatter. The truth is in ``.attrs``.

    For the time-series guide and tests (:doc:`/tsa`), offline.
    """
    import numpy as np
    import pandas as pd
    rng = np.random.default_rng(seed)
    idx = pd.date_range(start, end, freq=freq, inclusive="left")
    h = idx.hour + idx.minute / 60.0
    weekend = idx.day_of_week >= 5
    if holiday:
        weekend = weekend | (idx.normalize() == pd.Timestamp(holiday))
    floor = 1.0e-9
    day = np.clip(np.sin(np.pi * (h - 6) / 16), 0, None)                    # 06–22 h
    peaks = np.exp(-0.5 * ((h - 8) / 1.0) ** 2) + np.exp(-0.5 * ((h - 17.5) / 1.2) ** 2)
    excess = (2.0 * day + 0.6 * peaks) * np.where(weekend, 0.5, 1.0)
    if lockdown:
        excess = np.where(idx >= pd.Timestamp(lockdown), excess * lockdown_factor, excess)
    years = (idx - idx[0]) / pd.Timedelta("365.25D")
    t_h = (idx - idx[0]) / pd.Timedelta("1h")
    level = floor * (1 + excess) * (1 + trend_per_year * years) \
        * (1 + tide * np.sin(2 * np.pi * t_h / 12.4206))
    level = level * rng.lognormal(0.0, 0.12, len(idx))
    s = pd.Series(level, index=idx, name="RMS 1-20 Hz (m)")
    if gap:
        s.loc[gap[0]:gap[1]] = np.nan
    s.attrs.update(lockdown=lockdown, lockdown_factor=lockdown_factor, holiday=holiday,
                   gap=gap, trend_per_year=trend_per_year, tide_period_h=12.4206,
                   time_zone="local (no conversion needed)")
    return s


def synthetic_azimuths(start="2021-01-04", end="2022-12-26", freq="1h", microseism=(125.0, 35.0),
                       road=20.0, reinstall="2022-03-01", rotation=25.0,
                       gap=("2021-08-02", "2021-08-15"), seed=0):
    """Synthetic polarisation azimuths (axes, period 180°) with known content.

    Two sources: the microseism, whose axis swings with the season
    (*microseism* = (winter axis, amplitude): winter storms from the
    north-west, summer swell from elsewhere), and a road (*road* axis) that
    dominates on weekdays 07–19 h local (Europe/Brussels). The sensor is
    re-installed on *reinstall*, rotated by *rotation* degrees; data are
    missing during *gap*. Rectilinearity (0–1) is higher when one source dominates.

    :returns: DataFrame (naive UTC index) with ``azimuth`` (degrees, [0, 180))
        and ``rectilinearity``.
    """
    import numpy as np
    import pandas as pd

    rng = np.random.default_rng(seed)
    t = pd.date_range(start, end, freq=freq, inclusive="left")
    loc = t.tz_localize("UTC").tz_convert("Europe/Brussels")
    doy = loc.day_of_year.values
    h = loc.hour.values + loc.minute.values / 60.0
    work = (loc.day_of_week.values < 5) & (h >= 7) & (h < 19)
    a0, amp = microseism
    micro = a0 - amp * (1 - np.cos(2 * np.pi * (doy - 15) / 365.25)) / 2   # winter: a0
    p_road = np.where(work, 0.7, 0.1)
    from_road = rng.random(len(t)) < p_road
    axis = np.where(from_road, road, micro)
    kappa = np.where(from_road, 6.0, 3.0)
    noise = rng.vonmises(0.0, kappa) * 90.0 / np.pi                       # axial scatter
    az = axis + noise
    if reinstall is not None:
        az = az + np.where(t >= pd.Timestamp(reinstall), rotation, 0.0)
    rect = np.clip(np.where(from_road, 0.75, 0.55) + 0.12 * rng.standard_normal(len(t)), 0.05, 1)
    out = pd.DataFrame({"azimuth": az % 180.0, "rectilinearity": rect}, index=t)
    if gap is not None:
        out.loc[gap[0]:gap[1]] = np.nan
    return out


def synthetic_hv_azimuths(start="2021-01-04", end="2021-12-27", freq="1h",
                          freqs=None, seed=1):
    """Synthetic azimuth of the H/V maximum (axes, period 180°) per frequency.

    Below 1 Hz the microseism axis (seasonal, as :func:`synthetic_azimuths`),
    above 2 Hz the road axis (20°) on weekdays 07–19 h local and a random
    axis otherwise, a mix in between. Weights: the H/V maximum/minimum ratio
    (higher when one source dominates).

    :returns: ``(azimuth, weights)`` DataFrames, columns = frequencies (Hz).
    """
    import numpy as np
    import pandas as pd

    rng = np.random.default_rng(seed)
    freqs = np.geomspace(0.1, 20, 24) if freqs is None else np.asarray(freqs, float)
    t = pd.date_range(start, end, freq=freq, inclusive="left")
    loc = t.tz_localize("UTC").tz_convert("Europe/Brussels")
    doy = loc.day_of_year.values
    h = loc.hour.values
    work = (loc.day_of_week.values < 5) & (h >= 7) & (h < 19)
    micro = 125.0 - 35.0 * (1 - np.cos(2 * np.pi * (doy - 15) / 365.25)) / 2
    az, w = {}, {}
    for f in freqs:
        x = np.clip(np.log10(f / 1.0) / np.log10(2.0), 0, 1)               # 0 below 1 Hz, 1 above 2 Hz
        p_road = x * np.where(work, 0.9, 0.0)
        p_micro = (1 - x) * 0.9
        u = rng.random(len(t))
        axis = np.where(u < p_road, 20.0, np.where(u < p_road + p_micro, micro,
                                                   rng.uniform(0, 180, len(t))))
        kappa = np.where(u < p_road + p_micro, 4.0, 0.5)
        az[f] = (axis + rng.vonmises(0.0, kappa) * 90.0 / np.pi) % 180.0
        w[f] = np.clip(1.0 + 1.5 * (u < p_road + p_micro) + 0.3 * rng.standard_normal(len(t)),
                       1.0, None)
    return pd.DataFrame(az, index=t), pd.DataFrame(w, index=t)
