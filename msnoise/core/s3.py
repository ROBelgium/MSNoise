"""Waveforms from public S3 archives (EarthScope, SCEDC, NCEDC, GeoNet, GEOFON).

A DataSource URI ``s3://<preset>`` or ``s3://<endpoint>/<bucket>?layout=...``
gives an :class:`S3Client` with the ``get_waveforms_bulk`` interface of the
ObsPy FDSN client, so the preprocessing, PSD and amplitude steps stream from
S3 exactly as from FDSN. Anonymous HTTPS GET, no AWS credentials, no boto3.

Presets (``s3://earthscope`` ...)::

    earthscope  earthscope-geophysical-data (us-east-2), station-day files
                (all channels), open networks only (AK, IU, TA, ...)
    scedc       scedc-pds (us-west-2), channel-day
    ncedc       ncedc-pds (us-east-2), channel-day
    geonet      geonet-open-data (ap-southeast-2), channel-day
    gfz-ge      https://s3.gfz.de, bucket gc.ge, SDS

Custom: ``s3://https://s3.gfz.de/gc.cx?layout=sds``, or a key template with
``{net} {sta} {loc} {cha} {year} {doy}`` (``loc`` empty for no location),
e.g. ``?layout={year}/{net}/{sta}/{cha}.D/{net}.{sta}.{loc}.{cha}.D.{year}.{doy}``.
"""

import fnmatch
import io
import logging
import re
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import parse_qs, quote, urlsplit

__all__ = ["PRESETS", "S3Client", "parse_s3_uri"]

logger = logging.getLogger("msnoise.s3")

SDS = "{year}/{net}/{sta}/{cha}.D/{net}.{sta}.{loc}.{cha}.D.{year}.{doy}"

PRESETS = {
    "earthscope": ("https://earthscope-geophysical-data.s3.us-east-2.amazonaws.com", "",
                   "miniseed/{net}/{year}/{doy}/{sta}.{net}.{year}.{doy}"),
    "scedc": ("https://scedc-pds.s3.us-west-2.amazonaws.com", "",
              "continuous_waveforms/{year}/{year}_{doy}/{net}{sta5}{cha}{loc3}{year}{doy}.ms"),
    "ncedc": ("https://ncedc-pds.s3.us-east-2.amazonaws.com", "",
              "continuous_waveforms/{net}/{year}/{year}.{doy}/{sta}.{net}.{cha}.{loc}.D.{year}.{doy}"),
    "geonet": ("https://geonet-open-data.s3-ap-southeast-2.amazonaws.com", "",
               "waveforms/miniseed/{year}/{year}.{doy}/{sta}.{net}/{year}.{doy}.{sta}.{loc}-{cha}.{net}.D"),
    "gfz-ge": ("https://s3.gfz.de", "gc.ge", SDS),
}


def parse_s3_uri(uri):
    """``(base_url, key_template)`` of an ``s3://`` DataSource URI.

    :param uri: ``s3://earthscope`` (preset) or
        ``s3://https://host/bucket?layout=sds|<template>``.
    :raises ValueError: unknown preset, or a custom URI without a layout.
    """
    raw = uri[len("s3://"):].lstrip("/")
    if "://" not in raw:
        name = raw.strip("/").lower()
        if name not in PRESETS:
            raise ValueError(f"Unknown S3 preset {name!r}; known: {', '.join(PRESETS)}")
        host, bucket, tpl = PRESETS[name]
        return (f"{host}/{bucket}" if bucket else host), tpl
    parts = urlsplit(raw)
    layout = parse_qs(parts.query).get("layout", [""])[0]
    if not layout:
        raise ValueError(f"S3 URI {uri!r} needs ?layout=sds or a key template")
    tpl = SDS if layout.lower() == "sds" else layout
    return f"{parts.scheme}://{parts.netloc}{parts.path}".rstrip("/"), tpl


def _fields(net, sta, loc, cha, year, doy):
    return {"net": net, "sta": sta, "loc": loc, "cha": cha,
            "year": f"{year:04d}", "doy": f"{doy:03d}",
            "sta5": f"{sta:_<5}", "loc3": f"{loc:_<3}"}


class S3Client:
    """Minimal waveform client on an S3 archive (anonymous HTTPS).

    :param uri: the DataSource URI (see :func:`parse_s3_uri`).
    :param threads: parallel GETs.
    :param timeout: seconds per request.
    """

    def __init__(self, uri, threads=8, timeout=120):
        import requests
        self.uri = uri
        self.base, self.template = parse_s3_uri(uri)
        self.threads = threads
        self.timeout = timeout
        self._http = requests.Session()

    def __repr__(self):
        return f"S3Client({self.uri!r})"

    # keys
    def _has_wild(self, s):
        return any(c in s for c in "*?[")

    def keys_for(self, net, sta, loc, cha, day):
        """Object keys for one (net, sta, loc, cha) on one day.

        Wildcards in a field that the template uses are resolved by a
        bucket listing.
        """
        f = _fields(net, sta, loc, cha, day.year, day.julday)
        used = set(re.findall(r"{(\w+)}", self.template))
        wild = {k for k in ("net", "sta", "loc", "cha", "sta5", "loc3")
                if k in used and self._has_wild(f[k])}
        if not wild:
            return [self.template.format(**f)]
        # list from the fixed prefix, keep the keys matching the pattern
        first = min(self.template.index("{" + k + "}") for k in wild)
        prefix = self.template[:first].format(**f)
        pattern = fnmatch.translate(self.template.format(**f))
        return [k for k in self.list(prefix) if re.match(pattern, k)]

    def list(self, prefix):
        """All keys under *prefix* (S3 ListObjectsV2, paginated)."""
        import xml.etree.ElementTree as ET
        ns = "{http://s3.amazonaws.com/doc/2006-03-01/}"
        keys, token = [], None
        while True:
            params = {"list-type": "2", "prefix": prefix}
            if token:
                params["continuation-token"] = token
            r = self._http.get(self.base + "/", params=params, timeout=self.timeout)
            r.raise_for_status()
            root = ET.fromstring(r.content)
            keys += [e.text for e in root.iter(ns + "Key")]
            t = root.find(ns + "NextContinuationToken")
            if t is None:
                return keys
            token = t.text

    def get(self, key):
        """Bytes of one object, or ``None`` if it does not exist."""
        r = self._http.get(f"{self.base}/{quote(key)}", timeout=self.timeout)
        if r.status_code in (403, 404):     # S3 answers 403 for missing public keys
            return None
        r.raise_for_status()
        return r.content

    # FDSN-like interface
    def get_waveforms_bulk(self, bulk, **kwargs):
        """Stream for ``[(net, sta, loc, cha, t1, t2), ...]``.

        Same contract as :meth:`obspy.clients.fdsn.Client.get_waveforms_bulk`:
        raises :class:`~obspy.clients.fdsn.header.FDSNNoDataException` when
        nothing matches. A station-day file holding every channel is fetched
        once for all its channels.
        """
        from obspy import Stream, UTCDateTime, read
        from obspy.clients.fdsn.header import FDSNNoDataException

        wanted = {}       # key -> [(net, sta, loc, cha, t1, t2), ...]
        for net, sta, loc, cha, t1, t2 in bulk:
            loc = "" if loc in (None, "--") else loc
            t1, t2 = UTCDateTime(t1), UTCDateTime(t2)
            day = UTCDateTime(t1.date)
            while day < t2:
                for k in self.keys_for(net, sta, loc, cha, day):
                    wanted.setdefault(k, []).append((net, sta, loc, cha, t1, t2))
                day += 86400

        def fetch(key):
            data = self.get(key)
            if not data:
                return Stream()
            st = read(io.BytesIO(data), format="MSEED")
            out = Stream()
            for net, sta, loc, cha, t1, t2 in wanted[key]:
                out += st.select(network=net, station=sta, location=loc,
                                 channel=cha).slice(t1, t2)
            return out

        with ThreadPoolExecutor(max_workers=self.threads) as ex:
            parts = list(ex.map(fetch, list(wanted)))
        # No merge here (same as the FDSN client): day files can carry
        # slightly different sampling rates (50.0 vs 49.9999886), which
        # Stream.merge rejects; MSNoise preprocessing merges with tolerance.
        # Drop exact duplicates only (a channel selected twice in one bulk).
        seen, st = set(), Stream()
        for tr in (tr for p in parts for tr in p):
            k = (tr.id, tr.stats.starttime.ns, tr.stats.npts)
            if k not in seen:
                seen.add(k)
                st += tr
        if not st:
            raise FDSNNoDataException(f"No data in {self.uri} for the request")
        return st
