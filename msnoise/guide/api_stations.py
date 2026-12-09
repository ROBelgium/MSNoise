# Documentation module: the text below is the page "Stations API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.core.stations

Stations, data sources and the data-availability table.

- stations: :func:`get_stations`, :func:`update_station`,
  :func:`import_stationxml` (coordinates, channels, location codes),
  :func:`populate_stations` (from the archive or the availability table),
  :func:`get_station_pairs`, :func:`get_interstation_distance`
- data sources: where the waveforms of a station come from: a local
  archive (SDS or another structure) or an FDSN/EIDA service.
  :func:`add_data_source`, :func:`update_data_source`,
  :func:`resolve_data_source`
- availability: one row per waveform file found by ``scan-archive``, flagged
  ``N`` new, ``M`` modified or ``A`` archived (already used).
  ``new-jobs`` turns ``N``/``M`` rows into jobs. :func:`update_data_availability`,
  :func:`get_new_files`, :func:`mark_data_availability`
- reading: :func:`read_waveforms_from_availability`, :func:`get_waveform_path`
'''
