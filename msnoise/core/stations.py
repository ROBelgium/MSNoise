"""Stations, data sources and data availability."""

__all__ = [
    "pair_distance",
    "ARCHIVE_STRUCTURES",
    "add_data_source",
    "add_station",
    "match_stations",
    "remove_data_source",
    "remove_stations",
    "set_stations",
    "station_value",
    "check_stations_uniqueness",
    "get_data_availability",
    "get_data_source",
    "get_default_data_source",
    "distance_from_coords",
    "get_interstation_distance",
    "get_new_files",
    "get_station",
    "get_station_pairs",
    "get_stations",
    "get_waveform_path",
    "import_stationxml",
    "list_data_sources",
    "mark_data_availability",
    "mark_data_availability_refs",
    "read_waveforms_from_availability",
    "resolve_data_source",
    "to_sds",
    "update_data_availability",
    "folder_availability",
    "update_data_source",
    "update_station",
    "populate_stations",
]

import itertools
import logging

import numpy as np

from ..msnoise_table_def import Station, DataAvailability

logger = logging.getLogger('msnoise.stations')

#: Archive path templates keyed by structure name.
#: Used by :func:`~msnoise.s01_scan_archive` and :func:`populate_stations`.
ARCHIVE_STRUCTURES = {
    "SDS":  "YEAR/NET/STA/CHAN.TYPE/NET.STA.LOC.CHAN.TYPE.YEAR.DAY",
    "BUD":  "NET/STA/STA.NET.LOC.CHAN.YEAR.DAY",
    "IDDS": "YEAR/NET/STA/CHAN.TYPE/DAY/NET.STA.LOC.CHAN.TYPE.YEAR.DAY.HOUR",
    "PDF":  "YEAR/STA/CHAN.TYPE/NET.STA.LOC.CHAN.TYPE.YEAR.DAY",
}


def get_stations(session, all=False, net=None, format="raw"):
    """Get Stations from the database.

    :param all: Returns all stations from the database if True, or only
        stations where `used` = 1 if False (default)
    :param net: if set, limits the stations returned to this network

    :returns: list of :class:`~msnoise.msnoise_table_def.declare_tables.Station`
    """
    q = session.query(Station)
    if all:
        if net is not None:
            stations = q.filter(Station.net == net).order_by(Station.net).\
                order_by(Station.sta)
        else:
            stations = q.order_by(Station.net).order_by(Station.sta).all()
    else:
        stations = q.filter(Station.used.is_(True)).order_by(Station.net).\
            order_by(Station.sta)
        if net is not None:
            stations = stations.filter(Station.net == net).\
                order_by(Station.net).order_by(Station.sta)
    if format == "raw":
        return stations
    if format == "seed_id":
        output = []
        for sta in stations:
            if sta.used_location_codes is None:
                location_codes = []
            else:
                location_codes = sta.used_location_codes.split(",")
            if sta.used_channel_names is None:
                channels = []
            else:
                channels = []
                for i, chan in enumerate(sta.used_channel_names.split(",")):
                    if chan.count("?"):
                        for comp in ["Z", "N", "E", "1", "2"]:
                            channels.append(chan.replace("?", comp))
                    else:
                        channels.append(chan)

            for loc in location_codes:
                for chan in channels:
                    output.append("%s.%s.%s.%s" % (sta.net, sta.sta, loc, chan))
        return output



def get_station(session, net, sta):
    """Get one Station from the database.

    :param net: the network code
    :param sta: the station code

    :returns: a :class:`~msnoise.msnoise_table_def.declare_tables.Station` Object

    """
    return session.query(Station).filter(Station.net == net).\
        filter(Station.sta == sta).first()



def update_station(session, net, sta, X, Y, altitude, coordinates='UTM',
                   instrument='N/A', used=None):
    """Updates or Insert a new Station in the database.

    .. seealso :: :class:`msnoise.msnoise_table_def.declare_tables.Station`

    :param net: The network code of the Station
    :param sta: The station code
    :param X: The X coordinate of the station (Easting or Longitude)
    :param Y: The Y coordinate of the station (Northing or Latitude)
    :param altitude: The altitude of the station
    :param coordinates: The coordinates system. "DEG" is WGS84 latitude/
        longitude in degrees. "UTM" is expressed in meters.
    :param instrument: The instrument code, useful with PAZ correction
    :param used: Whether this station must be used in the computations.
        ``None`` (default): True for a new station, unchanged for an
        existing one (``msnoise station set … used=N`` is kept).
    """

    if coordinates == "DEG" and (not -90 <= Y <= 90 or not -180 <= X <= 180):
        raise ValueError("Coordinates must be valid WGS84 latitude (%.4f) and longitude (%.4f). " % (Y, X))

    station = session.query(Station).filter(Station.net == net).\
        filter(Station.sta == sta).first()
    if station is None:
        station = Station(net, sta, X, Y, altitude, coordinates,
                          True if used is None else used)
        session.add(station)
    else:
        station.X = X
        station.Y = Y
        station.altitude = altitude
        station.coordinates = coordinates
        if used is not None:
            station.used = used
    session.commit()
    return True



def get_station_pairs(session, net=None, include_single_station=False):
    """Returns an iterator over all possible station pairs.

    If auto-correlation is configured in the database, returns N*N pairs,
    otherwise returns N*(N-1)/2 pairs.

    :param net: Network code to filter for the pairs.

    :returns: An iterable of :class:`~msnoise.msnoise_table_def.declare_tables.Station` object
        pairs
    """
    stations = get_stations(session, all=False, net=net)
    if include_single_station:
        return itertools.combinations_with_replacement(stations, 2)
    return itertools.combinations(stations, 2)



def check_stations_uniqueness(session, station):
    """Check that a station id is unique, expanding NET.STA to NET.STA.LOC.

    :param station: station id (``NET.STA`` or ``NET.STA.LOC``).
    """
    # if the station is net.sta.loc, nothing to do
    if station.count(".") == 2:
        return station

    logging.info("It seems you're voluntarily missing the location code for"
                 " \"%s\". We'll handle this automatically, if there are no "
                 "conflicts." % station)
    net, sta = station.split(".")
    locs = get_station(session, net, sta).locs()
    if len(locs) != 1:
        logging.info("There are more than 1 location codes for this station: "
                     "%s" % locs)
        return station
    station += ".%s" % locs[0]
    logging.info("Found %s to be the unique solution for this station" % station)
    return station



def distance_from_coords(x1, y1, x2, y2, coordinates="DEG"):
    """Compute interstation distance in km from raw coordinate values.

    Pure function: no ORM objects required.  Used internally by
    :func:`get_interstation_distance` and by :meth:`MSNoiseResult.get_distance`
    in DB-free archive mode.

    :param x1: Longitude (DEG) or Easting (UTM) of station 1.
    :param y1: Latitude  (DEG) or Northing (UTM) of station 1.
    :param x2: Longitude (DEG) or Easting (UTM) of station 2.
    :param y2: Latitude  (DEG) or Northing (UTM) of station 2.
    :param coordinates: ``"DEG"`` for WGS-84 lat/lon, ``"UTM"`` for metres.
    :returns: Distance in kilometres.
    """
    if coordinates == "DEG":
        from obspy.geodetics import gps2dist_azimuth
        dist, _, _ = gps2dist_azimuth(y1, x1, y2, x2)
        return dist / 1e3
    return np.hypot(float(x2 - x1), float(y2 - y1)) / 1e3


def azimuth_from_coords(x1, y1, x2, y2, coordinates="DEG"):
    """Azimuth in degrees from point 1 to point 2 (clockwise from North).

    Pure function, counterpart of :func:`distance_from_coords`.
    """
    if coordinates == "DEG":
        from obspy.geodetics import gps2dist_azimuth
        _, az, _ = gps2dist_azimuth(y1, x1, y2, x2)
        return float(az)
    import math
    return float(math.degrees(math.atan2(x2 - x1, y2 - y1)) % 360.0)


def get_azimuth(station1, station2, coordinates="DEG"):
    """Azimuth (deg, from North) from station1 to station2.

    :param station1/station2: Station ORM objects (with X=lon, Y=lat).
    """
    return azimuth_from_coords(station1.X, station1.Y,
                               station2.X, station2.Y, coordinates)


def get_interstation_distance(station1, station2, coordinates="DEG"):
    """Returns the distance in km between `station1` and `station2`.

    :param station1: A Station object
    :param station2: A Station object
    :param coordinates: The coordinates system. "DEG" is WGS84 latitude/
        longitude in degrees. "UTM" is expressed in meters.

    :returns: The interstation distance in km
    :raises ValueError: the stations use different coordinate systems
        (degrees against metres gave a meaningless distance).
    """
    c1 = str(getattr(station1, "coordinates", None) or "DEG").upper()
    c2 = str(getattr(station2, "coordinates", None) or "DEG").upper()
    if c1 != c2:
        raise ValueError(f"{getattr(station1, 'net', '')}.{getattr(station1, 'sta', '')} "
                         f"({c1}) and {getattr(station2, 'net', '')}."
                         f"{getattr(station2, 'sta', '')} ({c2}): different "
                         f"coordinate systems, no distance")
    return distance_from_coords(
        station1.X, station1.Y, station2.X, station2.Y, coordinates
    )



def pair_distance(session, pair):
    """Interstation distance (km) of a job pair ``NET.STA.LOC:NET.STA.LOC``.

    0 for two channels of one station.

    :raises ValueError: a station is not in the project, or the two use
        different coordinate systems.
    """
    a, b = (p.split(".") for p in pair.split(":"))
    if a[:2] == b[:2]:
        return 0.0
    s1, s2 = get_station(session, a[0], a[1]), get_station(session, b[0], b[1])
    if s1 is None or s2 is None:
        raise ValueError(f"{pair}: station not in the project, no distance")
    if s1.coordinates != s2.coordinates:
        raise ValueError(f"{pair}: {s1.coordinates} and {s2.coordinates} "
                         f"coordinates, no distance")
    return get_interstation_distance(s1, s2, s1.coordinates)


def update_data_availability(session, net, sta, loc, chan, path, file, starttime,
                             endtime, data_duration, gaps_duration,
                             samplerate, data_source_id=None, existing=None,
                             commit=True):
    """Updates a DataAvailability object in the database.

    :param net: The network code of the Station
    :param sta: The station code
    :param chan: The component (channel)
    :param path: Path to the folder containing the file, **relative** to
        ``DataSource.uri``.
    :param file: The name of the file
    :param starttime: Start time of the file
    :param endtime: End time of the file
    :param data_duration: Cumulative duration of available data in the file
    :param gaps_duration: Cumulative duration of gaps in the file
    :param samplerate: Sample rate of the data in the file (in Hz)
    :param data_source_id: FK to DataSource. ``None`` → project default.
    :param existing: rows of the folder, ``{(file, net, sta, loc, chan): row}``
        (:func:`folder_availability`): no query per file; new rows are added.
    :param commit: ``False``: the caller commits (once per folder: on a
        database server each commit is a round trip, and a new connection).
    """
    key = (file, net, sta, loc, chan)
    if existing is not None:
        data = existing.get(key)
    else:
        data = session.query(DataAvailability).\
            filter(DataAvailability.path == path). \
            filter(DataAvailability.file == file).\
            filter(DataAvailability.net == net).\
            filter(DataAvailability.sta == sta). \
            filter(DataAvailability.loc == loc). \
            filter(DataAvailability.chan == chan).first()
    if data is None:
        flag = "N"
        data = DataAvailability(net, sta, loc, chan, path, file, starttime, endtime,
                                data_duration, gaps_duration, samplerate, flag,
                                data_source_id=data_source_id)
        session.add(data)
        if existing is not None:
            existing[key] = data
        toreturn = 1
    else:
        modified = False
        local_vals = {
            'net': net, 'sta': sta, 'loc': loc, 'chan': chan, 'path': path,
            'starttime': starttime, 'endtime': endtime,
            'data_duration': data_duration, 'gaps_duration': gaps_duration,
            'samplerate': samplerate,
        }
        for item, val in local_vals.items():
            if getattr(data, item) != val:
                modified = True
                break
        if modified:
            data.net = net
            data.sta = sta
            data.loc = loc
            data.chan = chan
            data.path = path
            data.starttime = starttime
            data.endtime = endtime
            data.data_duration = data_duration
            data.gaps_duration = gaps_duration
            data.samplerate = samplerate
            data.flag = "M"
            if data_source_id is not None:
                data.data_source_id = data_source_id
            toreturn = -1
        else:
            toreturn = 0
    if commit:
        session.commit()
    return toreturn


def folder_availability(session, path):
    """Data availability rows of one folder: ``{(file, net, sta, loc, chan): row}``.

    One query per folder for :func:`update_data_availability` (*existing*).
    """
    return {(d.file, d.net, d.sta, d.loc, d.chan): d
            for d in session.query(DataAvailability)
            .filter(DataAvailability.path == path)}



def get_new_files(session):
    """Returns the files marked "N"ew or "M"odified in the database.

    :returns: list of :class:`~msnoise.msnoise_table_def.declare_tables.DataAvailability`
    """

    return session.query(DataAvailability).\
        filter(DataAvailability.flag != 'A').\
        order_by(DataAvailability.starttime).all()



def get_data_availability(session, net=None, sta=None, loc=None, chan=None,
                          starttime=None, endtime=None):
    """Data availability rows of a station or a period.

    The :class:`~msnoise.msnoise_table_def.declare_tables.DataAvailability`
    objects for specific `net`, `sta`, `starttime` or `endtime`.

    :param net: Network code
    :param sta: Station code
    :param starttime: Start time of the search
    :param endtime: End time of the search

    :returns: list of :class:`~msnoise.msnoise_table_def.declare_tables.DataAvailability`
    """
    from sqlalchemy.sql.expression import func
    if not starttime:
        data = session.query(DataAvailability).\
            filter(DataAvailability.net == net).\
            filter(DataAvailability.sta == sta). \
            filter(DataAvailability.loc == loc). \
            filter(DataAvailability.chan == chan).all()
    elif not net:
        data = session.query(DataAvailability).\
            filter(DataAvailability.starttime <= endtime).\
            filter(DataAvailability.endtime >= starttime).all()
    else:
        data = session.query(DataAvailability).\
            filter(DataAvailability.net == net).\
            filter(DataAvailability.sta == sta). \
            filter(DataAvailability.loc == loc). \
            filter(func.DATE(DataAvailability.starttime) <= endtime.date()).\
            filter(func.DATE(DataAvailability.endtime) >= starttime.date()).all()
        if not len(data):
            data = session.query(DataAvailability). \
                filter(DataAvailability.sta == "MULTIPLEX"). \
                filter(func.DATE(DataAvailability.starttime) <= endtime.date()).\
                filter(
                func.DATE(DataAvailability.endtime) >= starttime.date()).all()
    return data



def mark_data_availability_refs(session, refs, flag):
    """Set the flag of the data availability rows *refs* (their ``ref`` ids)."""
    da = DataAvailability.__table__
    refs = list(refs)
    for k in range(0, len(refs), 500):
        session.execute(da.update().where(da.c.ref.in_(refs[k:k + 500]))
                        .values(flag=flag))
    session.commit()


def mark_data_availability(session, net, sta, flag):
    """Update the flag of the data availability rows of a station.

    All :class:`~msnoise.msnoise_table_def.declare_tables.DataAvailability`
    objects matching `net.sta` in the database.

    :param net: Network code
    :param sta: Station code
    :param flag: Status of the DataAvailability object: New, Modified or
        Archive. Values accepted are {'N', 'M', 'A'}
    """
    logging.debug("Updating: %s %s to flag=%s" %(net, sta, flag))
    da = DataAvailability.__table__
    stmt = da.update().where(da.c.sta==sta).where(da.c.net==net).\
        values(flag=flag)
    session.execute(stmt)
    session.commit()


# DataSource management

def add_data_source(session, name, uri="", data_structure="SDS",
                    auth_env="MSNOISE"):
    """Add a new :class:`~msnoise.msnoise_table_def.DataSource` to the database.

    :param name: Human label e.g. ``"local"``, ``"IRIS"``, ``"EIDA"``.
    :param uri: Data location URI. Schemes:
        - bare path or ``sds:///path`` → local SDS archive
        - ``fdsn://http://...``         → FDSN web service
        - ``eida://http://...``         → EIDA routing client
    :param data_structure: SDS sub-path format for local sources (default ``"SDS"``).
        Ignored for FDSN/EIDA.
    :param auth_env: Environment variable prefix for credentials
        (default ``"MSNOISE"``). Worker looks up
        ``{auth_env}_FDSN_USER``, ``{auth_env}_FDSN_PASSWORD``,
        ``{auth_env}_FDSN_TOKEN``.
    :returns: The created :class:`~msnoise.msnoise_table_def.DataSource` object.
    """
    from ..msnoise_table_def import DataSource
    validate_data_source(uri=uri, data_structure=data_structure)
    if session.query(DataSource).filter(DataSource.name == name).first():
        raise ValueError(f"A data source named {name!r} already exists.")
    ds = DataSource(name=name, uri=uri, data_structure=data_structure,
                    auth_env=auth_env)
    session.add(ds)
    session.commit()
    session.refresh(ds)
    logger.info(f"Added DataSource {name!r} (id={ds.ref}, uri={uri!r})")
    return ds


def validate_data_source(uri="", data_structure="SDS"):
    """Check a DataSource definition before it is stored.

    :param uri: empty/bare path, ``sds://…``, ``fdsn://http(s)://…`` or
        ``eida://http(s)://…``.
    :param data_structure: a known structure name or a custom path pattern.
    :raises ValueError: unsupported URI scheme or empty data structure.
    """
    from urllib.parse import urlsplit
    uri = (uri or "").strip()
    scheme = urlsplit(uri).scheme.lower() if "://" in uri else ""
    if scheme not in ("", "sds", "fdsn", "eida"):
        raise ValueError(f"Unsupported DataSource URI scheme {scheme!r}: use a "
                         f"path, sds://, fdsn://http(s)://… or eida://http(s)://…")
    if scheme in ("fdsn", "eida"):
        inner = uri.split("://", 1)[1]
        if not inner.lower().startswith(("http://", "https://")):
            raise ValueError(f"{scheme}:// URIs must wrap an http(s) URL, "
                             f"e.g. {scheme}://https://service.example.org")
    if scheme in ("", "sds") and not (data_structure or "").strip():
        raise ValueError("A local DataSource needs a data_structure (e.g. SDS).")


def get_data_source(session, id=None, name=None):
    """Retrieve a :class:`~msnoise.msnoise_table_def.DataSource` by id or name.

    :param id: Primary key of the DataSource.
    :param name: Human label of the DataSource.
    :returns: :class:`~msnoise.msnoise_table_def.DataSource` or ``None``.
    :raises ValueError: If neither *id* nor *name* is provided.
    """
    from ..msnoise_table_def import DataSource
    if id is not None:
        return session.query(DataSource).filter(DataSource.ref == id).first()
    if name is not None:
        return session.query(DataSource).filter(DataSource.name == name).first()
    raise ValueError("Provide either id or name")


def get_default_data_source(session):
    """Return the project default :class:`~msnoise.msnoise_table_def.DataSource`.

    The default is the ``DataSource`` with ``ref=1`` (created by the installer).

    :returns: :class:`~msnoise.msnoise_table_def.DataSource`.
    :raises RuntimeError: If no DataSource exists (installer not run).
    """
    from ..msnoise_table_def import DataSource
    ds = session.query(DataSource).filter(DataSource.ref == 1).first()
    if ds is None:
        raise RuntimeError(
            "No default DataSource found (ref=1). Has the installer been run?"
        )
    return ds


def list_data_sources(session):
    """Return all :class:`~msnoise.msnoise_table_def.DataSource` rows.

    :returns: List of :class:`~msnoise.msnoise_table_def.DataSource`.
    """
    from ..msnoise_table_def import DataSource
    return session.query(DataSource).order_by(DataSource.ref).all()


def update_data_source(session, id, **kwargs):
    """Update fields on an existing :class:`~msnoise.msnoise_table_def.DataSource`.

    :param id: Primary key of the DataSource to update.
    :param kwargs: Fields to update: ``name``, ``uri``, ``data_structure``,
        ``auth_env``.
    :returns: Updated :class:`~msnoise.msnoise_table_def.DataSource`.
    :raises ValueError: If the DataSource does not exist.
    """
    ds = get_data_source(session, id=id)
    if ds is None:
        raise ValueError(f"DataSource with id={id} not found")
    allowed = {"name", "uri", "data_structure", "auth_env", "archive_format", "network_code", "channels"}
    for key, val in kwargs.items():
        if key not in allowed:
            raise ValueError(f"Unknown DataSource field: {key!r}")
        setattr(ds, key, val)
    session.commit()
    logger.info(f"Updated DataSource id={id}: {kwargs}")
    return ds


def remove_data_source(session, ds):
    """Delete a data source that no station uses (never the default, id 1).

    :raises ValueError: default source, or stations still use it.
    """
    from ..msnoise_table_def import DataSource
    if ds.ref == 1:
        raise ValueError("Data source 1 is the project default and cannot be "
                         "removed; change its location instead.")
    n = session.query(Station).filter(Station.data_source_id == ds.ref).count()
    if n:
        raise ValueError(f"{n} station(s) use data source {ds.name!r}: assign "
                         f"them to another source first.")
    session.query(DataSource).filter(DataSource.ref == ds.ref).delete()
    session.commit()


# Station editing (shared by ``msnoise station`` and the web interface)

STATION_KEYS = {
    "used": "used (Y/N)",
    "loc": "location codes, comma separated, '--' = empty, '' = all",
    "chan": "channel names, comma separated (HHZ,HHE,HHN), '' = all",
    "x": "longitude (DEG) or easting (UTM)",
    "y": "latitude (DEG) or northing (UTM)",
    "altitude": "altitude, m",
    "coordinates": "DEG or UTM",
    "source": "data source name or id ('' = project default)",
}
STATION_ATTR = {"used": "used", "loc": "used_location_codes",
                "chan": "used_channel_names", "x": "X", "y": "Y",
                "altitude": "altitude", "coordinates": "coordinates",
                "source": "data_source_id"}


def match_stations(session, patterns):
    """Stations whose ``NET.STA`` matches one of *patterns* (wildcards, any case)."""
    import fnmatch
    pats = [p.upper() for p in patterns]
    return [s for s in get_stations(session, all=True)
            if any(fnmatch.fnmatchcase(f"{s.net}.{s.sta}".upper(), p)
                   for p in pats)]


def station_value(session, key, value):
    """Check one station field given as text; return the value to store.

    :param key: one of :data:`STATION_KEYS`.
    :raises ValueError: unknown key or invalid value.
    """
    value = "" if value is None else str(value).strip()
    if key == "used":
        if value.upper() not in ("Y", "N", "1", "0", "TRUE", "FALSE", "ON", "OFF"):
            raise ValueError(f"used={value!r}: use Y or N.")
        return value.upper() in ("Y", "1", "TRUE", "ON")
    if key in ("loc", "chan"):
        return value.replace(" ", "") or None
    if key in ("x", "y", "altitude"):
        try:
            return float(value or 0)
        except ValueError:
            raise ValueError(f"{key}={value!r} is not a number.")
    if key == "coordinates":
        if value.upper() not in ("DEG", "UTM"):
            raise ValueError("coordinates: DEG or UTM.")
        return value.upper()
    if key == "source":
        if value in ("", "default"):
            return None
        ds = (get_data_source(session, id=int(value)) if value.isdigit()
              else get_data_source(session, name=value))
        if ds is None:
            raise ValueError(f"No data source {value!r}.")
        return ds.ref
    raise ValueError(f"Unknown key {key!r}. Keys: " + ", ".join(STATION_KEYS))


def _check_coordinates(st):
    if st.coordinates == "DEG" and not (-90 <= (st.Y or 0) <= 90
                                        and -180 <= (st.X or 0) <= 180):
        raise ValueError(f"{st.net}.{st.sta}: x/y are not a valid "
                         f"longitude/latitude.")


def add_station(session, code, x=0.0, y=0.0, altitude=0.0, coordinates="DEG",
                used=True, loc=None, chan=None, source=None):
    """Add station *code* (``NET.STA``, no wildcard); values as text or typed.

    :raises ValueError: bad code, station exists, or an invalid value.
    """
    code = (code or "").strip()
    if code.count(".") != 1 or any(c in code for c in "*?[ "):
        raise ValueError(f"{code!r}: expected NET.STA (no wildcard).")
    net, sta = code.upper().split(".")
    if not net or not sta:
        raise ValueError(f"{code!r}: expected NET.STA.")
    if session.query(Station).filter(Station.net == net,
                                     Station.sta == sta).first():
        raise ValueError(f"{net}.{sta} exists already.")
    st = Station(net, sta, station_value(session, "x", x),
                 station_value(session, "y", y),
                 station_value(session, "altitude", altitude),
                 station_value(session, "coordinates", coordinates),
                 used if isinstance(used, bool) else station_value(session, "used", used))
    st.used_location_codes = station_value(session, "loc", loc)
    st.used_channel_names = station_value(session, "chan", chan)
    st.data_source_id = station_value(session, "source",
                                      "" if source is None else source)
    _check_coordinates(st)
    session.add(st)
    session.commit()
    return st


def set_stations(session, stations, changes):
    """Apply ``{key: text value}`` (keys of :data:`STATION_KEYS`) to *stations*.

    All or nothing: an invalid value changes no station.

    :returns: the typed values that were stored.
    :raises ValueError: an invalid value or coordinates.
    """
    typed = {k: station_value(session, k, v) for k, v in changes.items()}
    try:
        for s in stations:
            for k, v in typed.items():
                setattr(s, STATION_ATTR[k], v)
            _check_coordinates(s)
    except ValueError:
        session.rollback()
        raise
    session.commit()
    return typed


def remove_stations(session, stations, force=False):
    """Delete *stations*; with scanned files only if *force*.

    Their data availability goes too; files on disk are not touched.

    :raises ValueError: a station has scanned files and *force* is False.
    """
    for s in stations:
        q = session.query(DataAvailability).filter(
            DataAvailability.net == s.net, DataAvailability.sta == s.sta)
        n = q.count()
        if n and not force:
            session.rollback()
            raise ValueError(f"{s.net}.{s.sta} has {n} scanned file(s): set "
                             f"it unused instead, or remove it with its data "
                             f"availability.")
        if n:
            q.delete(synchronize_session=False)
        session.query(Station).filter(Station.ref == s.ref).delete(
            synchronize_session=False)
    session.commit()


def resolve_data_source(session, station):
    """Return the effective :class:`~msnoise.msnoise_table_def.DataSource` for a station.

    If the station has ``data_source_id`` set, that DataSource is returned.
    Otherwise the project default (``ref=1``) is used.

    :param station: :class:`~msnoise.msnoise_table_def.Station` ORM object.
    :returns: :class:`~msnoise.msnoise_table_def.DataSource`.
    """
    if station.data_source_id is not None:
        return get_data_source(session, id=station.data_source_id)
    return get_default_data_source(session)


# Station ↔ DataSource assignment



# StationXML import

def _filter_inventory(inv, stations=None, channels=None, existing=None):
    """Copy of *inv* with the selected stations and channels.

    Stations whose NET.STA matches one of the *stations* wildcards (all if
    None) and is in *existing* (a set of (NET, STA), all if None), and channels
    matching *channels* (e.g. 'HH?'). Networks or stations left empty are
    dropped.
    """
    import copy
    import fnmatch
    pats = [p.strip().upper() for p in stations or [] if p.strip()]
    inv = copy.deepcopy(inv)
    for network in inv.networks:
        keep = []
        for st in network.stations:
            code = f"{network.code}.{st.code}".upper()
            if pats and not any(fnmatch.fnmatchcase(code, p) for p in pats):
                continue
            if existing is not None and (network.code.upper(),
                                         st.code.upper()) not in existing:
                continue
            if channels:
                st.channels = [c for c in st.channels
                               if fnmatch.fnmatchcase(c.code.upper(),
                                                      channels.upper())]
                if not st.channels:
                    continue
            keep.append(st)
        network.stations = keep
    inv.networks = [n for n in inv.networks if n.stations]
    return inv


def import_stationxml(session, path_or_url, data_source_id=None,
                      save_to_response_path=True, stations=None,
                      channels=None, only_existing=False):
    """Create or update stations from a StationXML file or URL.

    FDSN station query with ``level=channel``; with their location codes and
    channels (empty location: ``"--"``).

    :param data_source_id: source of the imported stations (``None``: 1).
    :param save_to_response_path: also write the inventory into
        ``response_path`` (``<NET>.<STA>.xml``, or ``inventory_<time>.xml``
        for several networks), so ``remove_response`` finds it; a failure
        only warns.
    :param stations, channels: ``NET.STA`` and channel wildcards (``None``: all).
    :param only_existing: only update stations already in the project.
    :returns: ``(created, updated, saved_path)``.
    """
    import os
    import datetime as _dt
    from obspy import read_inventory
    logger.info(f"Importing StationXML from {path_or_url!r}")
    inv = read_inventory(path_or_url)
    if stations or channels or only_existing:
        existing = ({(s.net.upper(), s.sta.upper())
                     for s in session.query(Station).all()}
                    if only_existing else None)
        inv = _filter_inventory(inv, stations, channels, existing)
        if not inv.networks:
            logger.info(f"No station of {path_or_url!r} matches the filters")
            return 0, 0, None

    created = 0
    updated = 0
    for network in inv:
        for station in network:
            net = network.code
            sta = station.code
            X = station.longitude
            Y = station.latitude
            alt = station.elevation

            # Collect unique location codes and channel names from channel list.
            # Empty location code → "--" (MSNoise convention).
            locs  = sorted({ch.location_code or "--" for ch in station.channels})
            chans = sorted({ch.code for ch in station.channels})
            loc_str  = ",".join(locs)  if locs  else None
            chan_str = ",".join(chans) if chans else None

            existing = get_station(session, net, sta)
            if existing is None:
                new_sta = Station(
                    net=net, sta=sta,
                    X=X, Y=Y, altitude=alt,
                    coordinates="DEG",
                    used=True,
                    data_source_id=data_source_id,
                )
                if loc_str is not None:
                    new_sta.used_location_codes = loc_str
                if chan_str is not None:
                    new_sta.used_channel_names = chan_str
                session.add(new_sta)
                created += 1
                logger.debug(
                    f"  Created station {net}.{sta}"
                    + (f" locs={loc_str}" if loc_str else "")
                    + (f" chans={chan_str}" if chan_str else "")
                )
            else:
                existing.X = X
                existing.Y = Y
                existing.altitude = alt
                existing.coordinates = "DEG"
                if data_source_id is not None:
                    existing.data_source_id = data_source_id
                # keep a selection made by hand ('msnoise station add/set')
                if loc_str is not None and existing.used_location_codes is None:
                    existing.used_location_codes = loc_str
                if chan_str is not None and existing.used_channel_names is None:
                    existing.used_channel_names = chan_str
                updated += 1
                logger.debug(
                    f"  Updated station {net}.{sta}"
                    + (f" locs={loc_str}" if loc_str else "")
                    + (f" chans={chan_str}" if chan_str else "")
                )
    session.commit()
    logger.info(f"StationXML import done: {created} created, {updated} updated")

    # Optionally save inventory to response_path
    saved_path = None
    if save_to_response_path:
        try:
            from .config import get_config
            response_path = get_config(session, "response_path",
                                        category="global")
            if not response_path:
                logger.warning(
                    "response_path not configured — StationXML not saved to disk."
                )
            else:
                os.makedirs(response_path, exist_ok=True)
                # Build a deterministic filename from the inventory contents
                nets = list({net.code for net in inv})
                stas = list({sta.code for net in inv for sta in net})
                if len(nets) == 1 and len(stas) == 1:
                    fname = f"{nets[0]}.{stas[0]}.xml"
                elif len(nets) == 1:
                    fname = f"{nets[0]}.xml"
                else:
                    ts = _dt.datetime.now(tz=_dt.timezone.utc).strftime("%Y%m%dT%H%M%S")
                    fname = f"inventory_{ts}.xml"
                dest = os.path.join(response_path, fname)
                inv.write(dest, format="STATIONXML")
                saved_path = dest
                logger.info(f"Inventory saved to {dest!r}")
        except Exception as exc:  # noqa: BLE001 (logged)
            logger.warning(
                f"Could not save inventory to response_path: {exc}"
            )

    return created, updated, saved_path

def get_waveform_path(session, da):
    """Reconstruct the full absolute path for a DataAvailability record.

    Joins ``DataSource.uri`` with ``da.path`` and ``da.file``. A record
    without ``data_source_id`` uses the project default data source.

    :param da: :class:`~msnoise.msnoise_table_def.DataAvailability` ORM object.
    :returns: Absolute path string to the waveform file.
    """
    import os
    if da.data_source_id is not None:
        ds = get_data_source(session, id=da.data_source_id)
    else:
        ds = get_default_data_source(session)
    return os.path.join(ds.uri if ds and ds.uri else "", da.path, da.file)


def read_waveforms_from_availability(session, da_records, t_start, t_end, logger=None):
    """Read waveforms from a list of DataAvailability records into a Stream.

    Builds the full path for each record via :func:`get_waveform_path`
    (honouring the DataSource root), deduplicates paths, and reads each file
    sliced to ``[t_start, t_end]`` using ObsPy.  Files that cannot be read
    are silently skipped with a debug log.

    It turns data availability records into a waveform Stream; workers (PSD,
    new steps) use it instead of building ``os.path.join(f.path, f.file)``.

    :param da_records: Iterable of DataAvailability ORM objects.
    :param t_start: :class:`~obspy.core.utcdatetime.UTCDateTime` start.
    :param t_end: :class:`~obspy.core.utcdatetime.UTCDateTime` end.
    :param logger: Optional :class:`logging.Logger`; uses module logger if None.
    :returns: :class:`~obspy.core.stream.Stream` (may be empty).
    """
    import logging as _logging
    import obspy as _obspy

    _log = logger or _logging.getLogger("msnoise.stations")

    paths = list(dict.fromkeys(get_waveform_path(session, da) for da in da_records))
    st = _obspy.Stream()
    for fpath in paths:
        try:
            st += _obspy.read(fpath, starttime=t_start, endtime=t_end)
        except Exception as exc:  # noqa: BLE001 (logged)
            _log.debug(f"Could not read {fpath}: {exc}")
    return st



def to_sds(stats, year, jday):
    """Build an SDS-format relative file path from ObsPy trace stats.

    Returns a path string of the form::

        YYYY/NET/STA/CHAN.D/NET.STA.LOC.CHAN.D.YYYY.DDD

    :param stats: :class:`obspy.core.trace.Stats` object.
    :param year: 4-digit year integer.
    :param jday: Julian day-of-year integer (1-366).
    :returns: Relative SDS path string.
    """
    SDS = "YEAR/NET/STA/CHAN.TYPE/NET.STA.LOC.CHAN.TYPE.YEAR.JDAY"
    f = SDS.replace("YEAR", "%04i" % year)
    f = f.replace("NET",  stats.network)
    f = f.replace("STA",  stats.station)
    f = f.replace("LOC",  stats.location)
    f = f.replace("CHAN", stats.channel)
    f = f.replace("JDAY", "%03i" % jday)
    return f.replace("TYPE", "D")


def populate_stations(db, loglevel="INFO"):
    """Scan the default DataSource archive and populate the Station table.

    Walks the archive directory according to the configured ``data_structure``
    (SDS, BUD, IDDS, PDF, or a custom format).  Station coordinates are
    initialised to zero: use :func:`import_stationxml` afterwards to set
    real coordinates.  Existing non-zero coordinates are never reset to
    zero by a scan (#463).

    For custom data structures, a ``custom.py`` file in the current working
    directory must export a ``populate(data_folder)`` function that returns a
    ``{NET_STA: [net, sta, lon, lat, alt, coordinates]}`` dictionary.

    :param db: SQLAlchemy session.
    :param loglevel: Logging verbosity (default ``"INFO"``).
    :returns: ``True`` on success.
    """
    import glob
    import os
    import sys
    import traceback
    import logging as _logging
    from .db import get_logger

    logger = get_logger("msnoise.db_populate", loglevel, with_pid=True)
    logger.info("Populating the Station table")

    _ds = get_default_data_source(db)
    data_folder = _ds.uri or ""
    data_structure = _ds.data_structure or "SDS"
    network_override = _ds.network_code or "*"

    stationdict = {}
    if data_structure in ("SDS", "IDDS"):
        for di in sorted(glob.glob(os.path.join(data_folder, "*", "*", "*"))):
            sta = os.path.basename(di)
            net = os.path.basename(os.path.dirname(di))
            stationdict[f"{net}_{sta}"] = [net, sta, 0.0, 0.0, 0.0, "UTM"]
    elif data_structure == "BUD":
        for di in sorted(glob.glob(os.path.join(data_folder, "*", "*"))):
            sta = os.path.basename(di)
            net = os.path.basename(os.path.dirname(di))
            stationdict[f"{net}_{sta}"] = [net, sta, 0.0, 0.0, 0.0, "UTM"]
    elif data_structure == "PDF":
        for di in sorted(glob.glob(os.path.join(data_folder, "*", "*"))):
            sta = os.path.basename(di)
            stationdict[f"{network_override}_{sta}"] = [
                network_override, sta, 0.0, 0.0, 0.0, "UTM"]
    else:
        logger.warning(f"Unknown data_structure {data_structure!r} — "
                       "trying local custom.py parser.")
        try:
            sys.path.insert(0, os.getcwd())
            from custom import populate  # noqa: PLC0415
            stationdict = populate(data_folder)
        except Exception:  # noqa: BLE001 (logged)
            traceback.print_exc()
            _logging.error("No custom.py found in %s" % os.getcwd())
            return False
        finally:
            if os.getcwd() in sys.path:
                sys.path.remove(os.getcwd())

    for key, (net, sta, lon, lat, alt, coordinates) in stationdict.items():
        logger.info(f"Adding: {net}.{sta}")
        _add_scanned_station(db, net, sta, float(lon), float(lat),
                             float(alt), coordinates)
    return True


def _add_scanned_station(session, net, sta, lon, lat, altitude, coordinates):
    """Insert or update a station found by scanning the archive.

    Archive scans (SDS/BUD/IDDS/PDF) carry no coordinates (0, 0): in that
    case an existing station's real coordinates are preserved instead of
    being reset to 0/0 (#463).
    """
    if lon == 0.0 and lat == 0.0:
        station = session.query(Station).filter(Station.net == net).\
            filter(Station.sta == sta).first()
        if station is not None and (station.X != 0.0 or station.Y != 0.0):
            update_station(session, net=net, sta=sta, X=station.X, Y=station.Y,
                           altitude=station.altitude or altitude,
                           coordinates=station.coordinates)
            return True
    update_station(session, net=net, sta=sta, X=lon, Y=lat,
                   altitude=altitude, coordinates=coordinates)
    return True
