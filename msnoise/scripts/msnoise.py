import traceback
import logging
import inspect
import os
import sys

import sqlalchemy
from sqlalchemy import text
import time

import ast
import click

try:
    from .._version import version as __version__
except ImportError:
    __version__ = "0.0.0.dev0"


from .. import MSNoiseError, DBConfigNotFoundError
from ..core.db import connect, get_logger
from ..core.config import (delete_config_set, get_config, get_config_set_details, list_config_sets)

from ..msnoise_table_def import DataAvailability

from ..msnoise_table_def import Config
import contextlib


def project_db():
    """Database session of the project, closed when the command ends (also on an error).

    Exits with a message on a MSNoise 1.x database (other config table).
    """
    from contextlib import closing
    db = click.get_current_context().with_resource(closing(connect()))
    try:
        db.query(Config.category, Config.set_number).limit(1).all()
    except sqlalchemy.exc.OperationalError as e:
        if "column" in str(e) and "config" in str(e).lower():
            raise click.ClickException(
                "This folder holds a MSNoise 1.x database: MSNoise 2.x cannot read "
                "or upgrade it in place. Create a new 2.x project in another folder "
                "('msnoise db init') and copy your settings and stations (see "
                "'Coming from MSNoise 1.x' in the documentation).")
        raise
    return db


class HelpCommand(click.Command):
    """``--help`` that keeps the indented blocks of the docstring.

    The commands under ``Example::`` stay as written; Click reflows them
    otherwise.
    """
    def format_help_text(self, ctx, formatter):
        if not self.help:
            return
        text = inspect.cleandoc(self.help).partition("\f")[0]
        text = "\n\n".join("\b\n" + p if p[:1] in " \t" else p
                           for p in text.split("\n\n"))
        formatter.write_paragraph()
        with formatter.indentation():
            formatter.write_text(text.replace("::\n\n", ":\n\n"))


class SuggestGroup(click.Group):
    command_class = HelpCommand

    """Unknown command: suggest the closest ones (``scan_archive`` →
    ``scan-archive``) and a few shortcuts at the top level."""
    def resolve_command(self, ctx, args):
        name = args[0] if args else ""
        if name and not name.startswith("-") and self.get_command(ctx, name) is None:
            import difflib
            alias = _TOP_ALIASES.get(name) if ctx.parent is None else None
            if alias:
                ctx.fail(f"No such command '{name}'. Use: {alias}")
            visible = [n for n, c in self.commands.items() if not c.hidden]
            close = difflib.get_close_matches(name.replace("-", "_"),
                                              [v.replace("-", "_") for v in visible],
                                              n=3, cutoff=0.6)
            close = [v for v in visible if v.replace("-", "_") in close]
            hint = (f" Did you mean: {', '.join(close)}?" if close else
                    f" See '{ctx.command_path} --help'.")
            ctx.fail(f"No such command '{name}'.{hint}")
        return super().resolve_command(ctx, args)


_TOP_ALIASES = {
    "upgrade": "msnoise db upgrade",
    "init": "msnoise db init",
    "run": "msnoise utils run-workflow",
    "run-workflow": "msnoise utils run-workflow",
    "check": "msnoise config check",
    "status": "msnoise info",
    "add-band": "msnoise config add-band",
    "download": "msnoise utils download",
    "rotate": "msnoise cc rotate",
    "qc": "msnoise stats",
}


class OrderedGroup(SuggestGroup):
    """Click group listing sub-commands in definition order."""
    def list_commands(self, ctx):
        return self.commands.keys()


def run_threaded(main_func, ctx, *args, **kwargs):
    """Run *main_func* once (threads=1) or in parallel worker processes.

    Reads ``MSNOISE_threads``, ``MSNOISE_threadsdelay`` and
    ``MSNOISE_verbosity`` from *ctx.obj* so callers don't have to repeat
    that boilerplate.  Any positional *args* and extra keyword arguments
    are forwarded to *main_func* alongside ``loglevel``.
    """
    threads  = ctx.obj['MSNOISE_threads']
    delay    = ctx.obj['MSNOISE_threadsdelay']
    loglevel = ctx.obj['MSNOISE_verbosity']
    if threads > 1:
        try:
            from ..core.db import read_db_inifile
            if read_db_inifile().tech == 1:
                click.echo("⚠ SQLite and several workers (-t > 1): workers will "
                           "wait on database locks and may fail. Use MySQL or "
                           "PostgreSQL (MSNoiseDB) for parallel processing.",
                           err=True)
        except Exception:  # noqa: BLE001, S110 (best effort)
            pass
    from ..core import progress as _progress
    _cat = _progress.MODULE_CATEGORY.get(main_func.__module__.rsplit(".", 1)[-1])
    if main_func.__module__.endswith("s07_compute_dvv") and args:
        _cat = args[0]                         # mwcs_dtt_dvv, stretching_dvv…
    if _cat and _progress.wanted(ctx.obj):
        # a bar on screen, the log lines in logs/<step>_<time>.log
        codes = _progress.run_step(main_func, _cat, threads, delay, args,
                                   {"loglevel": loglevel, **kwargs})
        if any(codes):
            click.echo(f"✗ {sum(1 for c in codes if c)} of {threads} worker(s) "
                       f"failed; jobs they held may be left In progress: "
                       f"'msnoise reset {_cat}'.", err=True)
            sys.exit(1)
        return
    if threads == 1:
        main_func(*args, loglevel=loglevel, **kwargs)
    else:
        from multiprocessing import Process
        processes = []
        for i in range(threads):
            p = Process(target=main_func, args=args,
                        kwargs={"loglevel": loglevel, **kwargs})
            p.start()
            processes.append(p)
            time.sleep(delay)
        for p in processes:
            p.join()
        failed = [(i, p.exitcode) for i, p in enumerate(processes) if p.exitcode]
        if failed:
            click.echo(f"✗ {len(failed)} of {threads} workers failed (exit codes "
                       f"{', '.join(str(c) for _, c in failed)}); jobs they held "
                       f"may be left In progress: 'msnoise reset <step>'.", err=True)
            sys.exit(1)


def parse_extra_args(ctx, param, extra_args):
    """Click callback: turn ``key=value`` extra arguments into a dict."""
    kwargs = {}
    for e in extra_args:
        kw, value = e.split("=")
        try:
            kwargs[kw.replace("--", "")] = ast.literal_eval(value)
        except (ValueError, SyntaxError):
            kwargs[kw.replace("--", "")] = value
    return kwargs


def validate_verbosity(ctx, param, value):
    """Validate the --quiet and --verbose options to have it conflict with one another."""
    if param.name == 'quiet':
        excluded = 'verbose'
    elif param.name == 'verbose':
        excluded = 'quiet'
    if value and excluded in ctx.params:
        raise click.BadParameter('Cannot use both --quiet and --verbose option.')
    return value


def show_config_values(db):
    """Print global config values; green = modified from default."""
    from ..msnoise_table_def import Config as _Config
    rows = (db.query(_Config)
              .filter(_Config.category == "global")
              .filter(_Config.set_number == 1)
              .order_by(_Config.name)
              .all())
    for row in rows:
        value = row.value if row.value is not None else ""
        default_value = row.default_value if row.default_value is not None else ""
        display_value = value if value != "" else "''"
        modified = value != default_value
        line = (" M " if modified else "   ") + f"{row.name}: {display_value}"
        click.secho(line, fg="green" if modified else None)


def info_db_ini():
    """Show information stored in the db.ini file."""
    from ..core.db import read_db_inifile
    dbini = read_db_inifile()
    click.echo('Database information stored in the db.ini file:')
    if dbini.tech == 1:
        click.echo(' - database type: SQLite')
        click.echo(' - filename: {}'.format(dbini.hostname))
    elif dbini.tech == 2:
        click.echo(' - database type: MySQL')
        click.echo(' - hostname: {}'.format(dbini.hostname))
        click.echo(' - database: {}'.format(dbini.database))
        click.echo(' - username: {}'.format(dbini.username))
        click.echo(' - password: {}'.format('*' * len(dbini.password or '')))
        click.echo(' - table prefix: {}'.format(dbini.prefix if dbini.prefix else '(none)'))


def info_folders(db):
    """Show information about folders used by MSNoise."""
    from ..core.config import get_config
    click.echo('')
    click.echo('General:')

    click.echo(' - the MSNoise module is installed in: %s'
               % os.path.abspath(os.path.join(
                   os.path.dirname(__file__), '..', '..')))

    if os.path.isfile('db.ini'):
        click.echo(' - db.ini is present in the current directory')
    else:
        raise click.ClickException(
            "db.ini not found in the present directory: this is not an MSNoise "
            "project folder (create one with 'msnoise db init').")
    info_db_ini()

    click.echo('')
    click.echo('Configuration:')

    from ..msnoise_table_def import DataSource
    all_ds = db.query(DataSource).order_by(DataSource.ref).all()
    for _ds in all_ds:
        data_folder = _ds.uri or ""
        if data_folder and data_folder.startswith("fdsn://"):
            click.echo(" - DataSource '%s': FDSN → %s" % (_ds.name, data_folder[7:]))
        elif data_folder and data_folder.startswith("eida://"):
            click.echo(" - DataSource '%s': EIDA → %s" % (_ds.name, data_folder[7:]))
        elif data_folder and os.path.isdir(data_folder):
            click.echo(" - DataSource '%s': %s exists" % (_ds.name, data_folder))
        elif data_folder:
            click.secho(" - DataSource '%s': %s does not exist !" % (_ds.name, data_folder), fg='red')
        else:
            click.secho(" - DataSource '%s': no URI configured → set it with "
                        "'msnoise datasource set %s --uri /path/to/SDS'"
                        % (_ds.name, _ds.name), fg='yellow')

    output_folder = get_config(db, "output_folder")
    if os.path.isdir(output_folder):
        click.echo(" - %s exists" % output_folder)
    else:
        from ..core.workflow import get_workflow_job_counts
        done_count = get_workflow_job_counts(db).get('D', 0)
        if done_count > 0:
            click.secho(" - %s does not exist although %i jobs are Done: check "
                        "global.output_folder" % (output_folder, done_count),
                        fg='red')
        else:
            click.echo(" - %s not created yet (no step has run)" % output_folder)


def info_parameters(db):
    """Show global config values. Use 'msnoise config list' for full per-category detail."""
    click.echo('')
    click.echo('Global config  (green = modified | run "msnoise config list" for full detail)')
    show_config_values(db)


def info_stations(db):
    """Show information about configured stations."""
    from ..core.stations import get_stations
    click.echo('')
    click.echo('Stations:')
    click.echo('  NET.STA    Long.     Lat.    Alt.   Coord. Used?')
    s = None
    na_sign = '-'
    for s in get_stations(db, all=True):
        click.echo(' {:>8s}  {:>9s} {:>8s}  {:>6s}  {:3s}    {:1s}'.format(
                '{}.{}'.format(s.net, s.sta),
                '{:.4f}'.format(s.X) if s.X is not None else na_sign,
                '{:.4f}'.format(s.Y) if s.Y is not None else na_sign,
                '{:.1f}'.format(s.altitude) if s.altitude is not None else na_sign,
                s.coordinates or na_sign,
                'Y' if s.used else 'N'))
        click.echo("  | Location code(s): %s" % s.used_location_codes)
        click.echo("  | Channel names(s): %s" % s.used_channel_names)
    if s is None:
        click.echo(' ')


def info_jobs(db):
    """Show information about jobs registered in database."""
    from ..core.workflow import get_workflow_job_counts
    counts = get_workflow_job_counts(db)
    click.echo("Jobs:")
    for flag, label in [('T', 'Todo'), ('I', 'In Progress'), ('D', 'Done'), ('F', 'Failed')]:
        click.echo('  %s: %i' % (label, counts.get(flag, 0)))
    by_step = get_workflow_job_counts(db, by_step=True)
    if by_step:
        click.echo("")
        click.echo("  %-22s %7s %7s %7s %7s" % ("step", "Todo", "InProg", "Done", "Failed"))
        for step, c in by_step.items():
            line = "  %-22s %7i %7i %7i %7i" % (step, c["T"], c["I"], c["D"], c["F"])
            click.secho(line, fg='red' if c["F"] else None)
        if any(c["F"] for c in by_step.values()):
            click.echo("  Failed jobs: see the worker log, then "
                       "'msnoise reset <step>' to retry them.")


def info_plugins(db):
    """Show the configured plugins."""
    plugins = get_config(db, "plugins")
    if plugins:
        click.echo('')
        click.echo('Plugins: %s' % plugins)



@click.group(context_settings=dict(max_content_width=120), cls=OrderedGroup)
@click.option('-t', '--threads', default=1, help='Number of threads to use \
(only affects modules that are designed to do parallel processing)')
@click.option('-d', '--delay', default=1,  help='In the case of multi-threading'
                    ', defines the number of seconds to wait before launching '
                    'the next thread. Defaults to [1] second ')
@click.option('--no-progress', 'no_progress', is_flag=True, default=False,
              help='Print the log lines instead of progress bars (bars are '
                   'shown only on a terminal; MSNOISE_PROGRESS=0 does the same).')
@click.option('-v', '--verbose', is_flag=True, callback=validate_verbosity,
              help='Log DEBUG messages.')
@click.option('-q', '--quiet', is_flag=True, default=False,
              callback=validate_verbosity, help='Log warnings and errors only.')
@click.version_option(__version__)
@click.option("--theme", type=click.Choice(["msnoise", "msnoise_bright", "msnoise_dark",
                                           "msnoise_bright_dark", "light", "dark",
                                           "paper", "matplotlib"]),
              default=None, envvar="MSNOISE_THEME", show_envvar=True,
              help='Look of the plots: msnoise (as the documentation diagrams), '
                   'msnoise_bright (the vivid colours of the documentation), their '
                   '_dark versions, light, dark (dark screens), paper (print: small '
                   'fonts, 300 dpi), matplotlib (Matplotlib\'s own). Default: msnoise.')
@click.pass_context
def cli(ctx, threads, delay, no_progress, verbose, quiet, theme):
    """MSNoise: ambient seismic noise monitoring (dv/v) and PSD analysis.

    Run commands from the project folder (where db.ini is).

    \b
      msnoise db init              new project
      msnoise info                 status, jobs, next step
      msnoise utils run-workflow   process everything to do
      msnoise admin                web interface
    """
    ctx.obj['MSNOISE_threads'] = threads
    ctx.obj['MSNOISE_progress'] = not no_progress
    ctx.obj['MSNOISE_threadsdelay'] = delay
    ctx.obj['MSNOISE_verbosity'] = "INFO"
    # plot commands: the MSNoise theme unless asked otherwise (other commands
    # do not import Matplotlib)
    if theme or any("plot" in a for a in sys.argv[1:]):
        from ..plots.theme import set_theme
        set_theme(theme or "msnoise")
    if quiet:
        ctx.obj['MSNOISE_verbosity'] = "WARNING"
    elif verbose:
        ctx.obj['MSNOISE_verbosity'] = "DEBUG"
    global logger
    # the command owns the level of its process (tag "main"); workers
    # started with -t N set their own tag
    logger = get_logger('msnoise', ctx.obj['MSNOISE_verbosity'], with_pid=True)



@cli.command()
@click.option('-p', '--port', default=5000, show_default=True, help='Port to open')
@click.option('--host', default='127.0.0.1', show_default=True,
              help='Interface to bind. Plain HTTP (the access token travels '
                   'in clear): only use 0.0.0.0 on a trusted network.')
@click.option('--debug', is_flag=True, default=False,
              help='Enable the Flask/Werkzeug debugger (allows code execution; '
                   'never on a shared host).')
def admin(port, host, debug):
    """Start the web interface (http://localhost:5000 by default).

    Open the printed URL: it carries the access token (MSNOISE_ADMIN_TOKEN,
    or random). Step pages with live checks and previews of the parameters, workflow,
    jobs, stations and results. Run it from the
    project folder (where db.ini is).
    """
    from ..msnoise_admin import main
    main(port=port, host=host, debug=debug)



@cli.group(cls=OrderedGroup)
def datasource():
    """Where the waveforms are read from (local archive, FDSN, EIDA)."""


def _print_ds(ds):
    click.echo(f"  {ds.ref:>3}  {ds.name:<16} {ds.uri or '(no URI: current folder)':<45} "
               f"{ds.data_structure or '':<6} net={ds.network_code or '*'} "
               f"chan={ds.channels or '*'}")


@datasource.command(name="list")
def datasource_list():
    """List the data sources (id 1 is the project default)."""
    from ..core.stations import list_data_sources
    db = project_db()
    for ds in list_data_sources(db):
        _print_ds(ds)


@datasource.command(name="set")
@click.argument("name_or_id")
@click.option("--uri", default=None,
              help="Archive path, sds:///path, fdsn://https://… or eida://https://…")
@click.option("--structure", "data_structure", default=None,
              help="Archive layout for local sources: SDS, BUD, IDDS, PDF or a custom pattern")
@click.option("--network", "network_code", default=None, help="Network code filter ('*' = all)")
@click.option("--channels", default=None, help="Channel filter, e.g. 'HH?' ('*' = all)")
@click.option("--name", "new_name", default=None, help="Rename the data source")
@click.option("--auth-env", default=None,
              help="Prefix of the credential environment variables")
def datasource_set(name_or_id, uri, data_structure, network_code, channels, new_name,
                   auth_env):
    """Change a data source (NAME_OR_ID, e.g. 'local' or 1).

    \b
    Example:
      msnoise datasource set local --uri /data/SDS --structure SDS
    """
    from ..core.stations import (get_data_source, update_data_source,
                                 validate_data_source)
    db = project_db()
    ds = (get_data_source(db, id=int(name_or_id)) if str(name_or_id).isdigit()
          else get_data_source(db, name=name_or_id))
    if ds is None:
        raise click.BadParameter(f"No data source {name_or_id!r} "
                                 f"(see 'msnoise datasource list').")
    fields = {k: v for k, v in dict(uri=uri, data_structure=data_structure,
                                     network_code=network_code,
                                     channels=channels, name=new_name,
                                     auth_env=auth_env).items()
              if v is not None}
    if not fields:
        raise click.UsageError("Nothing to change: give --uri, --structure, "
                               "--network, --channels, --auth-env or --name.")
    try:
        validate_data_source(uri=fields.get("uri", ds.uri),
                             data_structure=fields.get("data_structure",
                                                       ds.data_structure))
    except ValueError as e:
        raise click.BadParameter(str(e))
    if "uri" in fields and "://" not in fields["uri"] and not os.path.isdir(fields["uri"]):
        click.echo(f"⚠ {fields['uri']} is not an existing folder.", err=True)
    ds = update_data_source(db, ds.ref, **fields)
    _print_ds(ds)


@datasource.command(name="add")
@click.argument("name")
@click.option("--uri", required=True,
              help="Archive path, sds:///path, fdsn://https://… or eida://https://…")
@click.option("--structure", "data_structure", default="SDS", show_default=True,
              help="Archive layout for local sources")
@click.option("--auth-env", default="MSNOISE", show_default=True,
              help="Prefix of the credential environment variables")
@click.option("--network", "network_code", default=None, help="Network code filter ('*' = all)")
@click.option("--channels", default=None, help="Channel filter, e.g. 'HH?' ('*' = all)")
def datasource_add(name, uri, data_structure, auth_env, network_code, channels):
    """Add a data source.

    Assign it with 'msnoise station set NET.STA source=NAME' or 'msnoise utils
    import-stationxml -d ID'.
    """
    from ..core.stations import add_data_source, update_data_source
    db = project_db()
    try:
        ds = add_data_source(db, name, uri=uri, data_structure=data_structure,
                             auth_env=auth_env)
        extra = {k: v for k, v in dict(network_code=network_code,
                                       channels=channels).items() if v is not None}
        if extra:
            ds = update_data_source(db, ds.ref, **extra)
    except ValueError as e:
        raise click.BadParameter(str(e))
    _print_ds(ds)


@datasource.command(name="remove")
@click.argument("name_or_id")
def datasource_remove(name_or_id):
    """Remove a data source that no station uses (not the default, id 1)."""
    from ..core.stations import get_data_source, remove_data_source
    db = project_db()
    ds = (get_data_source(db, id=int(name_or_id)) if str(name_or_id).isdigit()
          else get_data_source(db, name=name_or_id))
    if ds is None:
        raise click.BadParameter(f"No data source {name_or_id!r} "
                                 f"(see 'msnoise datasource list').")
    try:
        remove_data_source(db, ds)
    except ValueError as e:
        raise click.ClickException(str(e))
    click.echo(f"✓ Data source {ds.name!r} removed.")


# station
# NET.STA patterns accept wildcards ('BE.*', '*.UCC'); matching is
# case-insensitive. Only stations with used=Y are scanned and processed.

def _match_stations(db, patterns):
    """Stations whose NET.STA matches one of *patterns* (fnmatch)."""
    from ..core.stations import match_stations
    return match_stations(db, patterns)


@cli.group(cls=OrderedGroup)
def station():
    """Add, list, change and remove stations.

    \b
    Scan only a few stations of a large archive:
      msnoise station add BE.UCC BE.MEM BE.RCHB --chan HHZ,HHE,HHN
      msnoise scan-archive --init
    """


@station.command(name="list")
@click.argument("patterns", nargs=-1)
@click.option("--used", "only_used", is_flag=True,
              help="Only stations with used=Y.")
def station_list(patterns, only_used):
    """List stations (all, or those matching NET.STA patterns)."""
    from ..core.stations import get_stations
    from ..msnoise_table_def import DataAvailability
    from sqlalchemy import func
    db = project_db()
    stas = (_match_stations(db, patterns) if patterns
            else get_stations(db, all=True))
    if only_used:
        stas = [s for s in stas if s.used]
    if not stas:
        click.echo("No station" + (" matches." if patterns else
                   " yet: 'msnoise station add NET.STA', "
                   "'msnoise utils import-stationxml' or 'msnoise populate'."))
        return
    nda = dict(db.query(DataAvailability.net + "." + DataAvailability.sta,
                        func.count()).group_by(DataAvailability.net,
                                               DataAvailability.sta).all())
    click.echo(f"{'NET.STA':<14}{'used':<6}{'loc':<10}{'chan':<14}"
               f"{'X':>10}{'Y':>10}{'alt':>8} {'coord':<6}{'source':<8}files")
    for s in stas:
        key = f"{s.net}.{s.sta}"
        click.echo(f"{key:<14}{'Y' if s.used else 'N':<6}"
                   f"{s.used_location_codes or '*':<10}"
                   f"{s.used_channel_names or '*':<14}"
                   f"{(s.X or 0):>10.4f}{(s.Y or 0):>10.4f}"
                   f"{(s.altitude or 0):>8.1f} {s.coordinates or '':<6}"
                   f"{s.data_source_id or 1:<8}{nda.get(key, 0)}")
    click.echo(f"{len(stas)} station(s), "
               f"{sum(1 for s in stas if s.used)} used.")


@station.command(name="add")
@click.argument("stations", nargs=-1, required=True)
@click.option("--loc", default=None,
              help="Location codes, comma separated ('--' = empty). Default: all.")
@click.option("--chan", default=None,
              help="Channel names, comma separated (HHZ,HHE,HHN). Default: all.")
@click.option("--x", "x", type=float, default=0.0,
              help="Longitude (DEG) or easting (UTM).")
@click.option("--y", "y", type=float, default=0.0,
              help="Latitude (DEG) or northing (UTM).")
@click.option("--altitude", type=float, default=0.0, help="Altitude, m.")
@click.option("--coordinates", type=click.Choice(["DEG", "UTM"]),
              default="DEG", show_default=True,
              help="Units of x and y: degrees (longitude, latitude) or UTM "
                   "metres (easting, northing).")
@click.option("--source", default=None,
              help="Data source name or id (default: the project default).")
@click.option("--unused", is_flag=True, help="Add with used=N.")
def station_add(stations, loc, chan, x, y, altitude, coordinates, source,
                unused):
    """Add stations NET.STA by hand, before or instead of scanning.

    Only these stations' folders are scanned by 'msnoise scan-archive', so
    a few stations of a large SDS archive are quick to scan. Coordinates
    can come later from StationXML ('msnoise utils import-stationxml') or
    'msnoise station set NET.STA x=… y=…'.
    """
    from ..core.stations import add_station
    db = project_db()
    added = []
    for code in stations:
        try:
            st = add_station(db, code, x=x, y=y, altitude=altitude,
                             coordinates=coordinates, used=not unused,
                             loc=loc, chan=chan, source=source)
        except ValueError as e:
            raise click.ClickException(
                f"{e} Change an existing station with 'msnoise station set "
                f"NET.STA key=value'." if "exists" in str(e) else str(e))
        added.append(f"{st.net}.{st.sta}")
    click.echo(f"✓ Added {', '.join(added)}.")
    if x == 0.0 and y == 0.0:
        click.echo("  No coordinates: needed for distances and rotation. "
                   "Import StationXML or use 'msnoise station set "
                   "NET.STA x=… y=…'.")
    click.echo("  Next: msnoise scan-archive --init")


@station.command(name="set")
@click.argument("pattern")
@click.argument("assignments", nargs=-1, required=True)
def station_set(pattern, assignments):
    """Change stations matching PATTERN: key=value pairs.

    \b
    Keys: used, loc, chan, x, y, altitude, coordinates, source.
    Examples:
      msnoise station set "*" used=N
      msnoise station set BE.UCC used=Y chan=HHZ,HHE,HHN loc=--
      msnoise station set "BE.*" source=fdsn_be
    """
    db = project_db()
    stas = _match_stations(db, [pattern])
    if not stas:
        raise click.ClickException(f"No station matches {pattern!r} "
                                   f"(see 'msnoise station list').")
    from ..core.stations import set_stations
    raw = {}
    for a in assignments:
        if "=" not in a:
            raise click.BadParameter(f"{a!r}: expected key=value.")
        k, v = a.split("=", 1)
        raw[k.strip().lower()] = v.strip()
    try:
        changes = set_stations(db, stas, raw)
    except ValueError as e:
        raise click.ClickException(str(e))
    shown = {k: ("Y" if v else "N") if k == "used" else
             ("" if v is None else v) for k, v in changes.items()}
    click.echo(f"✓ {len(stas)} station(s) updated: "
               + ", ".join(f"{k}={v}" for k, v in shown.items()))
    if {"loc", "chan", "source"} & set(changes) or changes.get("used"):
        click.echo("  Next: msnoise scan-archive --init, then msnoise new-jobs")
    elif "used" in changes:
        click.echo("  Unused stations get no new jobs; their existing "
                   "results are kept.")


@station.command(name="remove")
@click.argument("patterns", nargs=-1, required=True)
@click.option("--force", is_flag=True,
              help="Also delete their data availability (files are not touched).")
def station_remove(patterns, force):
    """Remove stations matching NET.STA patterns.

    Stations with scanned data are kept unless --force: prefer
    'msnoise station set NET.STA used=N'. Existing jobs and results are
    not deleted.
    """
    from ..core.stations import remove_stations
    db = project_db()
    stas = _match_stations(db, patterns)
    if not stas:
        raise click.ClickException("No station matches "
                                   + " ".join(patterns) + ".")
    names = [f"{s.net}.{s.sta}" for s in stas]
    try:
        remove_stations(db, stas, force=force)
    except ValueError as e:
        raise click.ClickException(f"{e} ('msnoise station set NET.STA "
                                   f"used=N', or --force)")
    click.echo(f"✓ Removed {', '.join(names)}.")


@cli.group(cls=OrderedGroup)
def db():
    """Commands to interact with the database."""


@db.command(name="init")
@click.option('--tech', help='Database technology: 1=SQLite 2=MySQL/MariaDB 3=PostgreSQL',
              default=None)
@click.option('--auto-workflow', is_flag=True, default=False,
              help='Automatically create all default config sets, workflow steps and links '
                   'without prompting.')
@click.option('--from-yaml', 'from_yaml', default=None, metavar='PATH',
              help='Seed config sets and links from a project YAML (category_N + after keys).')
@click.option('--yes', '-y', is_flag=True, default=False,
              help='Skip interactive prompts, accepting all defaults.')
@click.option('--prefix', default=None,
              help='Table prefix, to share one database between projects '
                   '(asked interactively when --tech is not given).')
@click.option("--host", default=None,
              help="PostgreSQL/MySQL server, host or host:port (with --tech "
                   "2/3: no questions; password from MSNOISE_DB_PASSWORD).")
@click.option("--database", default=None, help="Database name (default msnoise).")
@click.option("--user", "db_user", default=None, help="Database user (default msnoise).")
def db_init(tech, auto_workflow, from_yaml, yes, prefix, host, database, db_user):
    """Create an MSNoise project in the current folder (database + db.ini).

    Refuses to run in a folder that is already a project."""
    import os
    if os.path.isfile("db.ini"):
        raise click.ClickException(
            "This folder is already an MSNoise project (db.ini exists). Use "
            "'msnoise db upgrade' to update it, or start in an empty folder.")
    if from_yaml:
        # validate the YAML before anything is created on disk
        if not os.path.isfile(from_yaml):
            raise click.ClickException(f"{from_yaml!r} not found.")
        try:
            import yaml
            with open(from_yaml) as fh:
                _doc = yaml.safe_load(fh)
        except (yaml.YAMLError, UnicodeDecodeError) as e:
            raise click.ClickException(f"{from_yaml!r} is not valid YAML: {e}")
        from ..core.config import check_project_yaml
        problems = check_project_yaml(_doc)
        if problems:
            raise click.ClickException(
                f"{from_yaml!r}: nothing created, fix the file first:\n  - "
                + "\n  - ".join(problems))
    if yes and tech is None:
        tech = 1  # non-interactive: SQLite with default file name
    click.echo('Launching the init')
    from ..s00_installer import main
    if (host or database or db_user) and str(tech) not in ("2", "3"):
        raise click.UsageError("--host/--database/--user need --tech 2 or 3.")
    result = main(int(tech) if tech is not None else None, prefix=prefix,
                  hostname=host, username=db_user,
                  database=database or "msnoise")
    if result != 0:
        raise click.ClickException("Database initialisation failed.")

    if from_yaml:
        click.echo(f'\nSeeding project config from {from_yaml!r}...')
        from ..core.config import create_project_from_yaml, get_config
        from ..core.fdsn import is_remote_source
        from ..msnoise_table_def import DataSource
        db = project_db()
        try:
            created, warnings = create_project_from_yaml(db, from_yaml)
        except ValueError as e:
            raise click.ClickException(str(e))
        click.echo(f'Created: {", ".join(created)}')
        for w in warnings:
            click.echo(f'Warning: {w}', err=True)
        click.echo('Setup complete!')

        _DEFAULT_START, _DEFAULT_END = "1970-01-01", "2100-01-01"
        startdate = get_config(db, "startdate")
        enddate   = get_config(db, "enddate")
        all_ds = db.query(DataSource).all()
        remote_ds = [d for d in all_ds if is_remote_source(d.uri or "")]
        if remote_ds:
            ds_names = ", ".join(d.name for d in remote_ds)
            click.echo(f"\nDataSource(s) '{ds_names}' use a remote source (FDSN/EIDA/S3).")
            if startdate == _DEFAULT_START or enddate == _DEFAULT_END:
                click.echo(
                    "  ⚠  startdate/enddate are still at default values "
                    f"({startdate} → {enddate}).\n"
                    "  Set them in your project.yaml or via `msnoise config set` "
                    "before downloading or creating jobs.",
                    err=True,
                )
            else:
                click.echo("  Next steps, either:\n"
                           "    msnoise utils download          # bulk: raw waveforms into SDS\n"
                           "    msnoise scan-archive --init && msnoise new-jobs --init\n"
                           "  or, to stream from FDSN during preprocessing:\n"
                           f"    msnoise utils create-jobs preprocess --date-range {startdate} {enddate}\n"
                           "  then:\n"
                           "    msnoise utils run-workflow")

        return

    if auto_workflow or yes or click.confirm(
        '\nWould you like to automatically create all default config sets, '
        'workflow steps and links?',
        default=True
    ):
        _create_default_workflow()
    click.echo("\nNext steps:\n"
               "  msnoise datasource set local --uri /path/to/your/SDS   # where the waveforms are\n"
               "  msnoise utils import-stationxml /path/to/*.xml          # stations + responses\n"
               "  msnoise config set global.startdate YYYY-MM-DD          # and enddate\n"
               "  msnoise scan-archive --init && msnoise new-jobs --init\n"
               "  msnoise utils run-workflow --dry-run                    # then without --dry-run")


def _create_default_workflow():
    """Create default config sets, workflow steps and links after db init."""
    from ..core.config import create_config_set
    from ..core.workflow import (create_workflow_steps_from_config_sets,
                            create_workflow_links_from_steps)

    from ..core.workflow import _BUILTIN_WORKFLOW_ORDER, OPT_IN_CATEGORIES
    ALL_CATEGORIES = [c for c in _BUILTIN_WORKFLOW_ORDER
                      if c != "global" and c not in OPT_IN_CATEGORIES]

    db = project_db()

    # 1. Config sets
    click.echo('\n[1/3] Creating default config sets...')
    created_sets = []
    for cat in ALL_CATEGORIES:
        set_number = create_config_set(db, cat)
        if set_number is not None:
            created_sets.append(f'{cat}_{set_number}')
    db.commit()
    if created_sets:
        click.echo(f'      Created: {", ".join(created_sets)}')
    else:
        click.echo('      All config sets already exist.')

    # 2. Workflow steps
    click.echo('[2/3] Creating workflow steps from config sets...')
    created, existing = create_workflow_steps_from_config_sets(db)
    click.echo(f'      Created {created} step(s), {existing} already existed.')

    # 3. Workflow links
    click.echo('[3/3] Creating workflow links between steps...')
    created, existing = create_workflow_links_from_steps(db)
    click.echo(f'      Created {created} link(s), {existing} already existed.')

    click.echo('\nSetup complete! Your workflow is ready to use.')


@db.command(name="update-loc-chan")
@click.pass_context
def db_da_stations_update_loc_chan(ctx):
    """Fill station location & channel codes from the data availability table.

    Warning: rewrites automatically, no confirmation.
    """
    from msnoise.core.stations import get_stations
    session = project_db()
    stations = get_stations(session)
    for sta in stations:
        # Select only the grouped columns (DISTINCT) so the query is valid
        # on strict SQL backends (PostgreSQL) as well as SQLite/MySQL.
        data = session.query(DataAvailability.loc, DataAvailability.chan). \
            filter(DataAvailability.net == sta.net). \
            filter(DataAvailability.sta == sta.sta). \
            distinct().all()
        locids = sorted(set(d.loc for d in data))
        chans = sorted(set(d.chan for d in data))
        # logger.info("%s.%s has locids:%s and chans:%s" % (sta.net, sta.sta,
        #                                                   locids, chans))
        sta.used_location_codes = ",".join(locids)
        sta.used_channel_names = ",".join(chans)
        session.commit()

def split_sql(sql):
    """SQL statements of *sql*, split on ``;`` outside quotes and comments."""
    out, cur, i, q = [], [], 0, None
    while i < len(sql):
        c = sql[i]
        if q:
            cur.append(c)
            if c == q:
                if i + 1 < len(sql) and sql[i + 1] == q:   # doubled quote
                    cur.append(sql[i + 1])
                    i += 1
                else:
                    q = None
        elif c in "'\"`":
            q = c
            cur.append(c)
        elif sql.startswith("--", i):
            j = sql.find("\n", i)
            i = len(sql) if j < 0 else j
            continue
        elif c == ";":
            out.append("".join(cur))
            cur = []
        else:
            cur.append(c)
        i += 1
    out.append("".join(cur))
    return [s.strip() for s in out if s.strip()]


@db.command(name="execute")
@click.argument('sql_command')
@click.option('-o', '--outfile', help='Output filename (?="request.csv")',
              default=None, type=str)
@click.option('-s', '--show', help='Show output (in case of SELECT statement)?',
              default=True, type=bool)
@click.pass_context
def db_execute(ctx, sql_command, outfile=None, show=True):
    """EXPERT MODE: execute 'sql_command' on the database.

    Use this command at your own risk!
    """
    db = project_db()
    conn = db.connection()
    for cmd in split_sql(sql_command):
        logger.info("Executing '%s'" % cmd)
        # sent as is: ':' in a value ('10:00:00') is not a bind parameter
        r = conn.exec_driver_sql(cmd)
        if r.returns_rows:
            result = r.fetchall()
            if not len(result):
                logger.info("The query returned no results, sorry.")
            else:
                import pandas as pd
                df = pd.DataFrame(result, columns=r.keys())
                if show:
                    pd.set_option('display.max_rows', None)
                    pd.set_option('display.max_columns', None)
                    pd.set_option('display.width', None)
                    pd.set_option('display.max_colwidth', None)
                    print(df)
                if outfile:
                    if outfile == "?":
                        df.to_csv("request.csv")
                    else:
                        df.to_csv("%s" % outfile)
    db.commit()



@db.command(name="upgrade")
def db_upgrade():
    """Upgrade a 2.x project database to this version (not a 1.x one: see the 1.x migration page).

    Ensures every parameter defined in the config CSV files is present in the
    database with its default value.  Covers all categories (global, cc, mwcs,
    psd, …) for every config set already in the DB — not just global params.

    Safe to run on an already up-to-date project: existing values are never
    overwritten.
    """
    from ..core.db import read_db_inifile

    db = project_db()
    dbini = read_db_inifile()
    prefix = (dbini.prefix + '_') if dbini.prefix != '' else ''

    from sqlalchemy import inspect as _sa_inspect
    _cols = {c["name"] for c in _sa_inspect(db.get_bind()).get_columns(
        f"{prefix}config")} if _sa_inspect(db.get_bind()).has_table(
        f"{prefix}config") else set()
    if _cols and "category" not in _cols:
        raise click.ClickException(
            "This is a MSNoise 1.x database: 2.x cannot upgrade it in place. "
            "Create a new 2.x project in another folder ('msnoise db init'), "
            "then copy your settings and stations (see the 'Coming from "
            "MSNoise 1.x' page of the documentation).")

    # tables added by newer versions (e.g. workflow_link_scopes)
    from ..msnoise_table_def import declare_tables as _dt
    from sqlalchemy import inspect as _insp
    _before = set(_insp(db.get_bind()).get_table_names())
    _dt(dbini.prefix).Base.metadata.create_all(db.get_bind(), checkfirst=True)
    _new = sorted(set(_insp(db.get_bind()).get_table_names()) - _before)
    if _new:
        click.echo(f"✓ New table(s): {', '.join(_new)}")

    from ..core.config import config_row, csv_parameters
    from ..core.workflow import get_workflow_chains
    categories = [c for c in get_workflow_chains() if csv_parameters(c) is not None]
    added = removed = 0
    for category in categories:
        existing_sets = [r[0] for r in db.query(Config.set_number)
                         .filter(Config.category == category).distinct()]
        # global always has set 1; other categories without a set have
        # nothing to upgrade (config create-set makes the first one)
        if not existing_sets:
            if category != "global":
                continue
            existing_sets = [1]
        rows = csv_parameters(category)
        for set_number in existing_sets:
            have = {n for (n,) in db.query(Config.name).filter(
                Config.category == category, Config.set_number == set_number)}
            for row in rows:
                if row["name"] not in have:
                    db.add(config_row(category, set_number, row))
                    added += 1

        # parameters removed from MSNoise: drop them from the project
        names = {row["name"] for row in rows}
        gone = (db.query(Config).filter(Config.category == category)
                .filter(~Config.name.in_(names)))
        for g in gone:
            click.echo(f"  removed {category}_{g.set_number}.{g.name} "
                       f"(no longer a parameter; its value was {g.value!r})")
            removed += 1
        gone.delete(synchronize_session=False)

        db.commit()

    click.echo(f"✓ DB upgrade complete: {added} new parameter(s) added, "
               f"{removed} removed, across {len(categories)} categories.")
    try:
        # Wire only categories new to this project (no step at all yet, e.g.
        # after a version that adds a step). Sets left unwired on purpose in
        # existing categories are reported, not wired.
        from ..core.workflow import wire_new_config_sets
        from ..msnoise_table_def import WorkflowStep
        _db = project_db()
        _steps = {(s.category, s.set_number) for s in _db.query(WorkflowStep).all()}
        _cats_with_steps = {c for c, _ in _steps}
        _sets = {(c, n) for c, n in _db.query(Config.category, Config.set_number)
                 .filter(Config.set_number.isnot(None)).distinct()}
        _unwired = sorted((c, n) for c, n in _sets - _steps
                          if c in _cats_with_steps and c != "global")
        if any(c not in _cats_with_steps and c != "global" for c, _ in _sets):
            n_steps, n_links = wire_new_config_sets(_db)
            if n_steps or n_links:
                click.echo(f"✓ Workflow: {n_steps} step(s) and {n_links} link(s) "
                           f"added for new categories.")
                _unwired = []   # wire_new_config_sets wired them too
        if _unwired:
            click.echo("ℹ Config sets not in the workflow (left as they are): "
                       + ", ".join(f"{c}_{n}" for c, n in _unwired)
                       + ". Add one with: msnoise config create-set … or the "
                         "web Parameters page.")
    except Exception as e:  # noqa: BLE001 (logged)
        click.echo(f"⚠ Could not sync workflow steps/links: {e}", err=True)



@db.command(name="export-yaml")
@click.argument("output", default="project.yaml", metavar="PATH")
@click.option("--all-values", is_flag=True, default=False,
              help="Write every config key, not just non-default values.")
def db_export_yaml(output, all_values):
    """Export the current project config to a project YAML file.

    The output can be re-applied to a fresh DB with:
    msnoise db init --from-yaml PATH
    """
    from ..core.config import export_project_to_yaml
    db = project_db()
    path = export_project_to_yaml(db, output, only_non_defaults=not all_values)
    click.echo(f"Project exported to {path!r}")


@db.command(name="dump")
@click.option("--format", default="csv", show_default=True,
              help="File format (pandas writer name, e.g. csv).")
def db_dump(format):
    """Dump the tables of this project to CSV files.

    ``jobs.csv``…, without the table prefix.
    """
    from ..msnoise_table_def import Base
    import pandas as pd

    if format != "csv":
        click.echo("Currently only the csv format is supported, sorry.", err=True)
        return
    db = connect()          # sets the table prefix of db.ini
    engine = db.get_bind()
    for table in Base.metadata.sorted_tables:
        name = table.info.get("msnoise_name", table.name)
        with engine.connect() as conn:
            rows = conn.execute(table.select()).all()
        df = pd.DataFrame(rows, columns=[c.name for c in table.columns])
        click.echo("Dumping table %s to %s.csv" % (table.name, name))
        df.to_csv("%s.csv" % name, index=False)


@db.command(name="import")
@click.argument("table")
@click.option("--format", default="csv", show_default=True,
              help="File format (pandas writer name, e.g. csv).")
@click.option("--force", is_flag=True, default=False,
              help="Replace the existing table (default: fail if it exists).")
def db_import(table, format, force):
    """Import MSNoise tables from files (CSV)."""
    from ..core.db import get_engine, read_db_inifile
    import pandas as pd
    dbini = read_db_inifile(inifile=os.path.join(os.getcwd(), 'db.ini'))

    if format == "csv":
        engine = get_engine(inifile=os.path.join(os.getcwd(), 'db.ini'))
        logger.info("Loading table %s from %s.csv" % (table, table))
        df = pd.read_csv("%s.csv" % table)
        if dbini.prefix:
            table = f"{dbini.prefix}_{table}"
        if force:
            if_exists = "replace"
        else:
            if_exists = "fail"
        try:
            if dbini.tech == 1:
                with engine.connect() as conn:
                    df.to_sql(table, conn.connection, if_exists=if_exists)
            else:
                df.to_sql(table, engine, if_exists=if_exists)
        except ValueError:
            traceback.print_exc()
            logger.info("You're probably getting the error above because the "
                  "table already exists, if you want to replace the table "
                  "with the imported data, then pass the --force option")
    else:
        logger.error("Currently only the csv format is supported, sorry.")


@cli.command()
@click.option('-j', '--jobs', is_flag=True, help='Jobs Info only')
def info(jobs):
    """Information about the install, the config and the jobs.

    Install, configuration, and the jobs and their status.
    """

    if not os.path.isfile('db.ini'):
        raise click.ClickException(
            "db.ini not found: this is not an MSNoise project folder (create "
            "one with 'msnoise db init').")

    db = project_db()
    if not jobs:
        info_folders(db)
        info_parameters(db)
        info_stations(db)
    info_jobs(db)
    info_plugins(db)
    try:
        from ..core.actions import getting_started
        todo = [(label, cmd) for label, done, cmd in getting_started(db) if not done]
        if todo:
            lab = todo[0][0]
            click.echo(f"\nNext: {lab[0].lower() + lab[1:]}: {todo[0][1]}")
    except Exception:  # noqa: BLE001, S110 (best effort)
        pass


@cli.group(cls=SuggestGroup)
def config():
    """Set, show or explain parameters, and sync station metadata.

    Depending on the subcommand.
    """





def _print_issues(issues):
    icon = {"error": ("✗", "red"), "warning": ("⚠", "yellow"), "info": ("ℹ", "cyan")}
    for i in issues:
        sym, col = icon.get(i.level, ("-", None))
        where = f" [{', '.join(i.steps)}]" if i.steps else ""
        click.secho(f"{sym} {i.message}{where}", fg=col, err=i.level != "info")
        if i.fix:
            click.echo(f"    → {i.fix}", err=i.level != "info")


@config.command(name='follow-band')
@click.argument('steps', nargs=-1, required=True)
def config_follow_band(steps):
    """Make the band of STEPS follow the filter (empty band parameters).

    A filter_N stands for every MWCS and wavelet step of its branch. An empty
    band is read from the step before it: MWCS and wavelet from the filter,
    wavelet dt/t from the wavelet step, wavelet dv/v from wavelet dt/t.

    \b
    Example:
      msnoise config follow-band filter_1
    """
    from ..core.actions import follow_filter_band
    db = project_db()
    try:
        changed = follow_filter_band(db, steps)
    except ValueError as e:
        raise click.ClickException(str(e))
    if not changed:
        click.echo("Every band already follows the filter.")
        return
    click.echo(f"✓ Following the filter band now: {', '.join(changed)}")
    click.echo("  Recompute them: msnoise reset <step> -a -d && msnoise utils run-workflow")


@config.command(name='add-band')
@click.argument('freqmin', type=float)
@click.argument('freqmax', type=float)
@click.option('--from-filter', 'from_filter', default=1, show_default=True,
              help='Filter set whose branch is copied.')
@click.pass_context
def config_add_band(ctx, freqmin, freqmax, from_filter):
    """Add a frequency band FREQMIN–FREQMAX (Hz) as a new processing branch.

    Copies filter_N and everything downstream of it (stack, reference,
    MWCS, stretching, wavelet, dv/v) with the band set to FREQMIN–FREQMAX,
    so each band has its own dv/v parameters. Then recompute the
    cross-correlations: msnoise reset cc -a -d && msnoise utils run-workflow
    """
    from ..core.actions import add_frequency_band
    db = project_db()
    try:
        names = add_frequency_band(db, freqmin, freqmax, from_filter)
    except ValueError as e:
        raise click.ClickException(str(e))
    click.echo(f"✓ New {freqmin:g}–{freqmax:g} Hz branch:")
    for old, new in names.items():
        click.echo(f"    {old:>20s} → {new}")
    click.echo("  Check it: msnoise config check")
    click.echo("  Compute it: msnoise reset cc -a -d && msnoise utils run-workflow")
    try:
        from ..core.actions import outdated_after_change
        from ..msnoise_table_def import WorkflowStep
        f = db.query(WorkflowStep).filter_by(category="filter",
                                             set_number=from_filter).first()
        if f is not None:
            n_done, n_steps, _ = outdated_after_change(db, "filter", from_filter,
                                                       all_branches=True)
            if n_done:
                click.echo(f"  (the CC step computes every band at once: this also "
                           f"recomputes the {n_done} Done jobs of the existing "
                           f"branches, {n_steps} steps)")
    except Exception:  # noqa: BLE001, S110 (best effort)
        pass


@config.command(name='remove-band')
@click.argument('filter_number', type=int)
@click.option('--yes', is_flag=True, help='Do not ask for confirmation.')
def config_remove_band(filter_number, yes):
    """Delete the frequency band of filter_N (the inverse of add-band).

    Deletes filter_N and the steps that only it feeds (its stacks, reference,
    MWCS, stretching, wavelet and dv/v sets), with their links and jobs.
    Steps shared with other bands are kept; result files on disk too.
    """
    from ..core.actions import band_steps, remove_frequency_band
    db = project_db()
    steps = band_steps(db, filter_number)
    if not steps:
        raise click.ClickException(f"No workflow step filter_{filter_number}.")
    click.echo("Will delete: " + ", ".join(s.step_name for s in steps))
    from ..core.actions import _downstream
    down, _ = _downstream(db, steps[0].step_id)
    shared = sorted(set(down) - {s.step_id for s in steps})
    if shared:
        from ..msnoise_table_def import WorkflowStep
        names = [w.step_name for w in db.query(WorkflowStep).filter(
            WorkflowStep.step_id.in_(shared))]
        click.echo("Kept (also used by other bands): " + ", ".join(sorted(names)))
    if not yes and not click.confirm("Continue?"):
        click.echo("Cancelled.")
        return
    try:
        gone = remove_frequency_band(db, filter_number)
    except ValueError as e:
        raise click.ClickException(str(e))
    click.echo(f"✓ Deleted {len(gone)} step(s). Result files on disk are kept.")


def _set_values(db, category, set_number):
    """``{name: value}`` of one config set (for the "no effect" rules)."""
    return {r.name: r.value for r in db.query(Config).filter(
        Config.category == category, Config.set_number == set_number)}


@config.command(name='explain')
@click.argument('name')
@click.pass_context
def config_explain(ctx, name):
    """Explain a parameter.

    What it does, unit, default, value in every set, and the current problems
    that involve it.

    NAME is a parameter name (maxlag) or category.name (mwcs.freqmin).
    """
    from ..core.checks import check_project
    from ..web import meta
    db = project_db()
    cat = None
    if "." in name:
        cat, name = name.split(".", 1)
    q = db.query(Config).filter(Config.name == name)
    if cat:
        q = q.filter(Config.category == cat)
    rows = q.order_by(Config.category, Config.set_number).all()
    if not rows:
        raise click.ClickException(f"No parameter named {name!r}. "
                                   f"'msnoise config list' shows them all.")
    for c in sorted({r.category for r in rows}):
        r0 = next(r for r in rows if r.category == c)
        unit = meta.unit(c, name)
        click.secho(f"{c}.{name}" + (f"  ({unit})" if unit else ""),
                    bold=True)
        click.echo(f"  {meta.definition(c, name) or r0.description or ''}")
        click.echo(f"  type {r0.param_type}, default {r0.default_value!r}"
                   + (f", one of {r0.possible_values}" if r0.possible_values else ""))
        from ..core.param_docs import depends_text, inactive_reason
        if depends_text(c, name):
            click.echo(f"  {depends_text(c, name)}")
        step_txt = meta.step_info(c).get("what", "")
        if step_txt:
            click.echo(f"  Step: {meta.step_info(c)['title']} — {step_txt}")
        for r in rows:
            if r.category == c:
                mark = "" if (r.value or "") == (r0.default_value or "") else "   (changed)"
                why = inactive_reason(c, name, _set_values(db, c, r.set_number))
                if why:
                    mark += f"   (no effect: {why})"
                click.echo(f"    {c}_{r.set_number}: {r.value!r}{mark}")
    issues = [i for i in check_project(db)
              if any(pp.split(".", 1)[-1] == name and (cat is None or pp.startswith(cat + "."))
                     for pp in i.params)]
    if issues:
        click.echo("")
        _print_issues(issues)


@config.command(name='links')
def config_links():
    """List the workflow links and the lineages they are limited to."""
    from ..core.workflow import get_link_scopes
    from ..msnoise_table_def import WorkflowLink, WorkflowStep
    db = project_db()
    names = {s.step_id: s.step_name for s in db.query(WorkflowStep).all()}
    scopes = get_link_scopes(db)
    for l in sorted(db.query(WorkflowLink).all(),
                    key=lambda l: (names.get(l.from_step_id, ""), names.get(l.to_step_id, ""))):
        a, b = names.get(l.from_step_id), names.get(l.to_step_id)
        via = scopes.get((a, b))
        click.echo(f"{a:>20s} → {b:<20s}" + (f" only after {' or '.join(sorted(via))}"
                                                if via else ""))


@config.command(name='link')
@click.argument('from_step', required=False)
@click.argument('to_step', required=False)
@click.option('--via', multiple=True, metavar='STEP',
              help='Use the link only for lineages through STEP (repeat for '
                   'several: any of them).')
@click.option('--all', 'all_lineages', is_flag=True,
              help='Remove the restriction: the link is used by every lineage.')
@click.option('--prune', 'prune_only', is_flag=True,
              help='Only delete jobs on lineages excluded by the current scopes.')
def config_link(from_step, to_step, via, all_lineages, prune_only):
    """Limit the link FROM_STEP → TO_STEP to some lineages.

    \b
    Example: two moving stacks share mwcs_1; mwcs_dtt_1 for stack_1 only,
    mwcs_dtt_2 for stack_2 only:
      msnoise config link mwcs_1 mwcs_dtt_1 --via stack_1
      msnoise config link mwcs_1 mwcs_dtt_2 --via stack_2
    Jobs already created on excluded lineages are deleted (files are kept).
    """
    from ..core.workflow import set_link_scope, prune_disallowed_jobs
    db = project_db()
    try:
        if prune_only:
            n = prune_disallowed_jobs(db)
            click.echo(f"✓ {n} job(s) deleted.")
            return
        if not (from_step and to_step):
            raise click.UsageError("FROM_STEP and TO_STEP are required.")
        if not via and not all_lineages:
            raise click.UsageError("Give --via STEP (one or more), or --all.")
        n = set_link_scope(db, from_step, to_step, () if all_lineages else via)
    except ValueError as e:
        raise click.ClickException(str(e))
    click.echo(f"✓ {from_step} → {to_step}: "
               + ("every lineage." if all_lineages else f"only after {' or '.join(via)}.")
               + (f" {n} job(s) on excluded lineages deleted." if n else ""))


@config.command(name='check')
@click.option('--json', 'as_json', is_flag=True, help='Print the issues as JSON.')
@click.option('--all', 'show_info', is_flag=True, help='Also show remarks (info).')
@click.pass_context
def config_check(ctx, as_json, show_info):
    """Check that the parameters work together.

    Filter bands vs sampling rate and preprocessing, dv/v bands vs filters,
    lag windows vs maxlag, components, reference period, workflow wiring,
    data sources. Exit code 1 when errors are found.
    """
    from ..core.checks import check_project
    db = project_db()
    issues = check_project(db, disk=True)
    shown = [i for i in issues if show_info or i.level != "info"]
    if as_json:
        import json
        click.echo(json.dumps([i.as_dict() for i in shown], indent=1,
                              ensure_ascii=False))
    elif not shown:
        click.secho("✓ No problem found.", fg="green")
    else:
        _print_issues(shown)
        n = {l: sum(1 for i in issues if i.level == l)
             for l in ("error", "warning", "info")}
        click.echo(f"\n{n['error']} error(s), {n['warning']} warning(s), "
                   f"{n['info']} remark(s)"
                   + ("" if show_info else " (--all to show remarks)"))
    if any(i.level == "error" for i in issues):
        ctx.exit(1)


def _config_key(ctx, key):
    """``(category, set_number, name)`` of a dotted KEY; exits on a bad key."""
    from ..core.config import parse_config_key
    try:
        return parse_config_key(key)
    except ValueError as e:
        click.echo(f"Error: {e}", err=True)
        ctx.exit(1)


def _config_row(ctx, key):
    """``(db, Config row, category, set_number, name)``; exits if it does not exist."""
    category, set_number, name = _config_key(ctx, key)
    db = project_db()
    row = (db.query(Config).filter(Config.name == name, Config.category == category,
                                   Config.set_number == set_number).first())
    if row is None:
        click.echo(f"Error: parameter '{name}' not found in {category} set "
                   f"{set_number}.", err=True)
        ctx.exit(1)
    return db, row, category, set_number, name


@config.command(name='set',
                context_settings={"ignore_unknown_options": True})
@click.argument('key')
@click.argument('value')
@click.pass_context
def config_set(ctx, key, value):
    """Set a configuration parameter using dot notation.

    \b
    KEY format:
      name                   →  global parameter (e.g. output_folder)
      category.name          →  category set 1  (e.g. cc.cc_sampling_rate)
      category.N.name        →  explicit set N  (e.g. mwcs.2.mwcs_wlen)

    \b
    Examples:
      msnoise config set output_folder /data/output
      msnoise config set cc.cc_sampling_rate 25
      msnoise config set cc.2.cc_sampling_rate 25
      msnoise config set mwcs.2.mwcs_wlen 10
      msnoise config set global.hpc Y
      msnoise config set refstack.ref_begin -5    (negative values work)
      msnoise config set refstack.ref_begin -5D   (rolling, time span)
    """
    from ..core.config import set_config_value

    category, set_number, name = _config_key(ctx, key)
    db = project_db()
    _prev = db.query(Config.value).filter(
        Config.category == category, Config.set_number == set_number,
        Config.name == name).scalar()
    try:
        stored = set_config_value(db, category, set_number, name, value)
    except ValueError as e:
        click.echo(f"Error: {e}", err=True)
        if "not found" in str(e):
            cats = sorted({r.category for r in db.query(Config)
                           .filter(Config.name == name)})
            sets = sorted({n for (n,) in db.query(Config.set_number)
                           .filter(Config.category == category,
                                   Config.name == name)})
            if sets and set_number not in sets:
                how = ("msnoise config add-band FMIN FMAX" if category == "filter"
                       else f"msnoise config create-set {category}")
                click.echo(f"{category}_{set_number} does not exist (sets: "
                           f"{', '.join(f'{category}_{n}' for n in sets)}). "
                           f"Create one with '{how}'.", err=True)
            elif cats:
                click.echo(f"'{name}' exists in: {', '.join(cats)}. Use e.g. "
                           f"'msnoise config set {cats[0]}.{name} {value}' "
                           f"(or {cats[0]}.N.{name} for set N).", err=True)
            else:
                click.echo(f"Use 'msnoise config list {category}' to see "
                           f"available parameters.", err=True)
        ctx.exit(1)
        return
    click.echo(f"✓  {category}.{set_number}.{name}  =  {stored}")
    try:  # parameters that this value makes used / unused
        from ..core.param_docs import inactive_reason, unused_params
        now = _set_values(db, category, set_number)
        why = inactive_reason(category, name, now)
        if why:
            click.echo(f"   Note: {name} has no effect while {why}.")
        before = unused_params(category, {**now, name: _prev})
        after = unused_params(category, now)
        on = [n for n in before if n not in after and n != name]
        off = [n for n in after if n not in before and n != name]
        if on:
            click.echo(f"   Now used: {', '.join(on)}.")
        if off:
            click.echo(f"   Now without effect: {', '.join(off)}.")
    except Exception:  # noqa: BLE001, S110 (best effort)
        pass
    if name == "cc_sampling_rate":
        other = "preprocess" if category == "cc" else "cc"
        vals = {v for (v,) in db.query(Config.value).filter(
            Config.category == other, Config.name == name)}
        def _f(v):
            try:
                return float(v)
            except (TypeError, ValueError):
                return v
        if vals and {_f(v) for v in vals} != {_f(stored)}:
            click.echo(f"   ⚠ {other}.cc_sampling_rate is {', '.join(sorted(vals))}: "
                       f"both must be equal (msnoise config set "
                       f"{other}.cc_sampling_rate {stored}).", err=True)
    try:
        from ..core.actions import outdated_after_change
        n_done, n_steps, cmd = outdated_after_change(db, category, set_number)
        if cmd and str(_prev) != str(stored):
            click.echo(f"   {n_done} Done job(s) in {n_steps} step(s) were computed "
                       f"with the old value. To recompute: {cmd} (add --clear "
                       f"to delete their results first: needed when the change "
                       f"can remove times, e.g. reference, moving stack, period)")
    except Exception:  # noqa: BLE001, S110 (best effort)
        pass


@config.command(name='get')
@click.argument('key')
@click.pass_context
def config_get(ctx, key):
    """Get a configuration parameter value using dot notation.

    \b
    KEY format:
      name                   →  global parameter
      category.name          →  category set 1
      category.N.name        →  explicit set N

    \b
    Examples:
      msnoise config get output_folder
      msnoise config get cc.cc_sampling_rate
      msnoise config get mwcs.2.mwcs_wlen
    """
    db, row, category, set_number, name = _config_row(ctx, key)
    default_marker = " *" if row.value != row.default_value else ""
    click.echo(f"{category}.{set_number}.{name}  =  {row.value}{default_marker}  "
               f"[{row.param_type or 'str'}]  (default: {row.default_value})")


@config.command(name='list')
@click.argument('filter_key', required=False, default=None,
                metavar='[CATEGORY[.N]]')
@click.pass_context
def config_list(ctx, filter_key):
    """List configuration parameters, optionally filtered.

    \b
    Examples:
      msnoise config list              # all categories, all sets
      msnoise config list cc           # all cc sets
      msnoise config list mwcs.2       # mwcs set 2 only

    Non-default values are marked with *. Parameters without effect for the
    current values of their set (e.g. pws_power with stack_method=linear)
    say so.
    """
    from ..core.param_docs import unused_params

    # Parse the optional filter
    filter_category = None
    filter_set = None
    if filter_key:
        parts = filter_key.split(".")
        filter_category = parts[0]
        if len(parts) >= 2:
            try:
                filter_set = int(parts[1])
            except ValueError:
                click.echo(f"Error: invalid set number in {filter_key!r}", err=True)
                ctx.exit(1)
                return

    db = project_db()
    q = db.query(Config).order_by(
        Config.category, Config.set_number, Config.name)
    if filter_category:
        q = q.filter(Config.category == filter_category)
    if filter_set is not None:
        q = q.filter(Config.set_number == filter_set)

    rows = q.all()
    if not rows:
        click.echo("No configuration parameters found.")
        return

    current_header = None
    unused = {}
    for row in rows:
        k = (row.category, row.set_number)
        if k not in unused:
            unused[k] = unused_params(row.category, {
                r.name: r.value for r in rows
                if (r.category, r.set_number) == k})
        header = f"{row.category}  (set {row.set_number})"
        if header != current_header:
            if current_header is not None:
                click.echo("")
            click.echo(f"\n{header}")
            click.echo("─" * len(header))
            current_header = header

        from ..core.param_docs import unit as _unit
        marker = " *" if row.value != row.default_value else "  "
        name_col  = f"{row.name:<40}"
        unit = _unit(row.category, row.name)
        val_col   = f"{str(row.value) + (' ' + unit if unit else ''):<20}"
        type_col  = f"[{row.param_type or 'str'}]"
        why = unused[k].get(row.name)
        line = f"  {name_col}{val_col}{marker} {type_col}"
        if why:
            click.echo(line + click.style(f"  no effect: {why}", dim=True))
        else:
            click.echo(line)


@config.command(name='reset')
@click.argument('key')
@click.pass_context
def config_reset(ctx, key):
    """Reset a configuration parameter to its default value.

    \b
    KEY format: same dot notation as 'config set'.

    \b
    Examples:
      msnoise config reset cc.cc_sampling_rate
      msnoise config reset mwcs.2.mwcs_wlen
    """
    from ..core.config import update_config

    db, row, category, set_number, name = _config_row(ctx, key)
    update_config(db, name, row.default_value,
                  category=category, set_number=set_number)
    db.commit()
    click.echo(f"✓  {category}.{set_number}.{name}  reset to  {row.default_value}")



@config.command()
@click.argument('set_name')
@click.option('--wire/--no-wire', default=True, show_default=True,
              help='Also create the workflow step and its links')
@click.pass_context
def create_set(ctx, set_name, wire):
    """Create a configuration set for a workflow category.

    SET_NAME: workflow category (e.g. filter, stack, mwcs, mwcs_dtt).

    By default the matching workflow step (e.g. stack_2) and its links are
    created too, next to the first set of the category, so the new set is
    used by the next run.

    A new frequency band is not a single set (filter, MWCS band, …): use
    'msnoise config add-band FMIN FMAX'.

    \b
    Example (a second moving-stack set):
      msnoise config create-set stack
      msnoise config set stack.2.mov_stack "(('2D','1D'))"
    """
    from ..core.config import create_config_set

    if set_name == "global":
        raise click.ClickException("a project has one global set (global_1).")
    if set_name == "filter" and wire:
        raise click.ClickException(
            "a new frequency band needs its own filter, MWCS band and the steps "
            "after them: use 'msnoise config add-band FMIN FMAX' (or "
            "'create-set filter --no-wire' to only create the parameter set).")
    db = project_db()
    set_number = create_config_set(db, set_name)
    if set_number is None:
        raise click.BadParameter(f"Unknown category {set_name!r} (no "
                                 f"config_{set_name}.csv).")
    click.echo(f"✓ Config set {set_name}_{set_number} created "
               f"(edit with 'msnoise config set {set_name}.{set_number}.<name> VALUE').")
    if wire:
        from ..core.workflow import add_step_like
        try:
            _, n_links = add_step_like(db, set_name, set_number)
            n_steps, err = 1, None
        except ValueError as e:
            n_steps, n_links, err = 0, 0, str(e)
        if err:
            click.echo(f"⚠ Workflow wiring: {err}", err=True)
        else:
            click.echo(f"✓ Workflow: {n_steps} step(s), {n_links} link(s) added. "
                       f"Check with 'msnoise config show-workflow-graph'.")
        click.echo("  Existing results are not recomputed: create jobs for "
                   "the new branch with 'msnoise reset <upstream step> -a -d' "
                   "or 'msnoise new-jobs'.")


@config.command()
@click.argument('set_name')
@click.argument('set_number', type=int)
@click.option('--confirm', is_flag=True,
              help='Skip confirmation prompt')
@click.option('--cascade', is_flag=True,
              help='Also delete the workflow step(s), links and jobs using this set')
def delete_set(set_name, set_number, confirm, cascade):
    """Delete a configuration set.

    SET_NAME: The category name (e.g., mwcs, mwcs_dtt)
    SET_NUMBER: The set number to delete

    The global set cannot be deleted. A set used by a workflow step is only
    deleted with --cascade (which removes that step, its links and jobs).
    """
    session = project_db()

    try:
        # Show details of what will be deleted
        details = get_config_set_details(session, set_name, set_number)

        if not details:
            raise click.ClickException(
                f"Config set '{set_name}' set_number {set_number} not found.")

        click.echo(f"Config set '{set_name}' set_number {set_number} contains {len(details)} entries:")
        for detail in details:
            click.echo(f"  - {detail['name']}: {detail['value']}")

        if not confirm:
            if not click.confirm("\nAre you sure you want to delete this config set?"):
                click.echo("Deletion cancelled.")
                return

        # Perform deletion
        if delete_config_set(session, set_name, set_number, cascade=cascade):
            click.echo(f"✓ Successfully deleted config set '{set_name}' set_number {set_number}")
        else:
            raise click.ClickException(
                f"Failed to delete config set '{set_name}' set_number {set_number}")

    except click.ClickException:
        raise
    except Exception as e:  # noqa: BLE001 (re-raised)
        raise click.ClickException(str(e))


@config.command()
@click.option('--category', '-c', help='Filter by category name')
def list_sets(category):
    """List all configuration sets."""
    session = project_db()

    try:
        sets = list_config_sets(session, category)

        if not sets:
            if category:
                click.echo(f"No config sets found for category '{category}'")
            else:
                click.echo("No config sets found")
            return

        click.echo("Configuration Sets:")
        click.echo("=" * 60)
        click.echo(f"{'Category':<20} {'Set #':<8} {'Entries':<8}")
        click.echo("-" * 60)

        for cat, set_num, count in sets:
            click.echo(f"{cat:<20} {set_num:<8} {count:<8}")

    except Exception as e:  # noqa: BLE001 (re-raised)
        raise click.ClickException(str(e))   # exit status 1, not 0




@config.command()
@click.argument('old_set_name')
@click.argument('old_set_number', type=int)
@click.argument('new_set_name')
@click.argument('new_set_number', type=int)
@click.option('--no-wire', is_flag=True,
              help="Do not add the copy to the workflow (default: it gets the "
                   "same links as the copied set, like the web Copy button).")
def copy_set(old_set_name, old_set_number, new_set_name, new_set_number, no_wire):
    """Copy a configuration set to a new set number of the same category.

    The copy is added to the workflow next to the copied set (same upstream
    and downstream steps), unless --no-wire.

    \b
    Example:
      msnoise config copy-set stack 1 stack 2
    """
    from ..core.config import copy_config_set
    if new_set_name != old_set_name:
        raise click.ClickException(
            "a config set can only be copied within its own category "
            "(parameters differ between categories).")
    session = project_db()
    try:
        exists = session.query(Config).filter(
            Config.category == new_set_name,
            Config.set_number == new_set_number).first()
        overwrite = False
        if exists:
            if not click.confirm(f"Config set '{new_set_name}' set_number "
                                 f"{new_set_number} already exists. Overwrite?"):
                click.echo("Copy cancelled.")
                return
            overwrite = True
        dst = copy_config_set(session, old_set_name, old_set_number,
                              new_set_number, overwrite=overwrite)
        click.echo(f"✓ Copied '{old_set_name}' #{old_set_number} to "
                   f"'{new_set_name}' #{dst}.")
        if not no_wire and old_set_name != "global":
            from ..core.workflow import add_step_like
            from ..msnoise_table_def import WorkflowStep
            if not session.query(WorkflowStep).filter_by(
                    category=new_set_name, set_number=dst).first():
                name, n_links = add_step_like(
                    session, new_set_name, dst, like=f"{old_set_name}_{old_set_number}")
                session.commit()
                click.echo(f"✓ Workflow step {name} added next to "
                           f"{old_set_name}_{old_set_number} ({n_links} link(s)).")
    except ValueError as e:
        click.echo(f"Error: {e}", err=True)

@config.command()
@click.pass_context
def show_workflow_graph(ctx):
    """Show the workflow graph (steps, links, scopes)."""
    from ..core.workflow import get_workflow_graph

    session = project_db()
    graph = get_workflow_graph(session)

    names = {n["id"]: n["name"] for n in graph['nodes']}
    children, has_parent = {}, set()
    for e in graph['edges']:
        children.setdefault(e["from"], []).append(e["to"])
        has_parent.add(e["to"])

    click.echo('Workflow graph (step → next steps):')
    seen = set()

    from ..core.workflow import get_link_scopes
    scopes = get_link_scopes(session)

    cats = {n["id"]: n.get("category") for n in graph['nodes']}

    def _walk(nid, depth, parent=None):
        via = scopes.get((names.get(parent), names.get(nid))) if parent else None
        via_txt = f"  [only after {' or '.join(sorted(via))}]" if via else ""
        note = ""
        descend = nid not in seen
        if cats.get(nid) == "refstack" and cats.get(parent) == "filter":
            # the reference is built from the filter's daily CCFs; its dv/v
            # steps belong to the stacks it is paired with (shown there)
            note = "  (reference; dv/v under the paired stacks)"
            descend = False
        elif cats.get(nid) == "refstack" and cats.get(parent) == "stack":
            note = "  (paired reference)"
            descend = True
        elif nid in seen:
            note = " (see above)"
        click.echo("  " + "    " * depth + ("└─ " if depth else "")
                   + names.get(nid, str(nid)) + via_txt + note)
        if not descend:
            return
        if cats.get(nid) != "refstack":
            seen.add(nid)
        order = {"stack": 0, "refstack": 1}
        for c in sorted(children.get(nid, []),
                        key=lambda i: (order.get(cats.get(i), 2), names.get(i, ""))):
            _walk(c, depth + 1, nid)

    for n in graph['nodes']:
        if n["id"] not in has_parent:
            _walk(n["id"], 0)

@cli.command()
@click.argument('jobtype')
@click.option('-a', '--all', 'alljobs', is_flag=True,
              help='Reset all jobs regardless of flag (default: only I and F).')
@click.option('-d', '--downstream', is_flag=True,
              help='Also reset all steps reachable downstream from JOBTYPE.')
@click.option('-r', '--rule', help="Only jobs matching this SQL condition, e.g. "
                                   "\"day>='2019-01-01'\".")
@click.option('--clear', is_flag=True,
              help='Also delete the results of the reset steps (needs -a, '
                   'not with --rule), so nothing of the previous run remains.')
@click.option('-y', '--yes', is_flag=True, help='With --clear: do not ask.')
@click.option('--in-progress', 'in_progress', is_flag=True,
              help='Only the In progress jobs (not the Failed ones): workers '
                   'killed (e.g. at the walltime of an HPC array). Run it '
                   'once no worker of the step is running.')
def reset(jobtype, alljobs, downstream, rule, clear, yes, in_progress):
    """Reset jobs to "T"odo.

    JOBTYPE can be a step name (e.g. cc_1) or a category (e.g. cc, stack).
    A category resets all active steps of that category. ``DA`` marks all
    data files Modified (new_jobs then re-queues their days).
    --downstream additionally resets every step reachable via WorkflowLinks.

    Examples:

    \b
      msnoise reset cc_1          # reset in-progress and failed cc_1 jobs
      msnoise reset cc            # reset all cc_N steps
      msnoise reset cc_1 -a       # reset all cc_1 jobs (any flag)
      msnoise reset cc_1 -a -d    # reset cc_1 and everything downstream
      msnoise reset cc -a -d      # reset all cc_N and everything downstream
      msnoise reset refstack_1 -a -d --clear   # also delete their results
      msnoise reset cc --in-progress   # after an HPC array: killed workers only

    Results are merged into the existing files: a change that writes fewer
    times (another reference, moving stack or period) leaves the old values
    of the other times. --clear deletes the results of the reset steps
    first.
    """
    from ..core.db import read_db_inifile
    from ..core.workflow import reset_jobs
    dbini = read_db_inifile()
    prefix = (dbini.prefix + '_') if dbini.prefix != '' else ''
    session = project_db()
    if jobtype.upper() == "DA":
        n = session.execute(text("UPDATE {0}data_availability SET flag='M'"
                                 .format(prefix))).rowcount
        session.commit()
        click.echo(f"{n} data availability row(s) marked Modified: "
                   f"'msnoise new-jobs' re-queues their days.")
        return
    if in_progress and (alljobs or clear):
        raise click.UsageError("--in-progress resets In progress jobs only: "
                               "not with -a or --clear.")
    if clear and (not alljobs or rule):
        raise click.UsageError("--clear needs -a and no --rule: it deletes all "
                               "the results of the steps.")
    counts = {}
    try:
        reset_steps = reset_jobs(session, jobtype, alljobs=alljobs,
                                 reset_e=not in_progress,
                                 downstream=downstream, rule=rule, counts=counts)
    except ValueError as e:
        raise click.BadParameter(str(e), param_hint="JOBTYPE")
    except Exception as e:  # noqa: BLE001 (re-raised) - bad --rule
        raise click.ClickException(f"reset failed: {e}")
    from ..core.workflow import get_workflow_job_counts
    try:
        by_step = get_workflow_job_counts(session, by_step=True)
    except Exception:  # noqa: BLE001 (fallback)
        by_step = {}
    if clear:
        import shutil
        from ..core.actions import step_output_dirs
        from ..core.config import get_config
        root = get_config(session, "output_folder")
        seeds = ([jobtype] if jobtype in reset_steps and "_" in jobtype
                 and jobtype.rsplit("_", 1)[1].isdigit()
                 else [s for s in reset_steps if s.rsplit("_", 1)[0] == jobtype])
        dirs = step_output_dirs(root, reset_steps, through=seeds if downstream
                                and not jobtype.startswith("global") else None)
        if dirs:
            click.echo(f"Results to delete ({len(dirs)} folder(s)):")
            for d in dirs[:20]:
                click.echo(f"  {d}")
            if len(dirs) > 20:
                click.echo(f"  … and {len(dirs) - 20} more")
            if yes or click.confirm("Delete them?", default=False):
                for d in dirs:
                    shutil.rmtree(d)
                click.echo(f"Deleted {len(dirs)} folder(s).")
            else:
                click.echo("Results kept (jobs are reset).")
        else:
            click.echo("No results to delete.")
    total = sum(counts.values())
    for name in reset_steps:
        n = counts.get(name, 0)
        done = by_step.get(name, {}).get("D", 0)
        hint = (f" ({done} Done kept; add -a to recompute them)"
                if not n and not alljobs and done else "")
        click.echo(f"  {name}: {n} job(s) back to To do{hint}")
    click.echo(f"Reset {total} job(s) in {len(reset_steps)} step(s)."
               + (" Run 'msnoise utils run-workflow'." if total else ""))




@cli.command()
@click.option('--fromDA',  help='Populates the station table '
                                'using network and station codes'
                                ' found in the data_availability'
                                ' table, overrides the default'
                                ' workflow step.',
              is_flag=True)
@click.pass_context
def populate(ctx, fromda):
    """Find networks and stations from the archive file names.

    Fast; only works with known archive structures, or with custom code
    provided by the user.
    """
    loglevel = ctx.obj['MSNOISE_verbosity']
    db = project_db()
    if fromda:
        logger.info("Populating the Station table")
        logger.info("Overriding workflow...")
        stations = db.query(DataAvailability.net, DataAvailability.sta). \
            group_by(DataAvailability.net, DataAvailability.sta)

        from ..core.stations import _add_scanned_station
        for net, sta in stations:
            logger.info('Adding: %s.%s' % (net, sta))
            # no coordinates in the archive: keep those already known (#463)
            _add_scanned_station(db, net, sta, 0.0, 0.0, 0.0, 'UTM')
        logger.info("Checking the available loc ids and chans...")
        ctx.invoke(db_da_stations_update_loc_chan)
    else:
        from ..core.stations import populate_stations
        populate_stations(db, loglevel=loglevel)


@cli.command(name='scan-archive')
@click.option('-i', '--init', is_flag=True, help='First run ?')
@click.option('--path',  help='Scan all files in specific folder, overrides the'
                              ' default workflow step.')
@click.option('-r', '--recursively', is_flag=True,
              help='When scanning a path, walk subfolders automatically ?')
@click.option('--crondays',
              help='Number of past days to monitor, typically used in cron jobs '
                   "(overrides the 'crondays' configuration value). "
                   'Must be a float representing a number of days, or designate '
                   " weeks, days, and/or hours using the format 'Xw Xd Xh'.")
@click.pass_context
def scan_archive(ctx, init, crondays, path, recursively):
    """Scan the archive and insert into the Data Availability table."""
    from .. import s01_scan_archive as s01scan_archive
    from ..core import progress as _progress
    nthreads = ctx.obj['MSNOISE_threads']
    if path:
        if not os.path.isdir(path):
            logging.critical('Cannot scan from %s: not such directory.' % path)
            sys.exit(1)
        logging.info('Overriding workflow: only scanning path'
                     ' %s (%srecursively)'
                     % (path, '' if recursively else 'non-'))
        s01scan_archive.main(init, nthreads, crondays, path, recursively,
                             progress=_progress.wanted(ctx.obj))
    else:
        s01scan_archive.main(init, nthreads, crondays,
                             progress=_progress.wanted(ctx.obj))


@cli.group(name="plot", cls=SuggestGroup)
def plot():
    """Commands to trigger plots (data availability, station map)."""


# Shared plot options — reused across all plot commands
show_option = click.option('--show/--no-show', default=True, show_default=True,
                           help='Open the figure in a window.')
outfile_option = click.option('-o', '--outfile', default=None, type=str,
                               help='Output filename (?=auto). Supports any matplotlib format, '
                                    'e.g. ?.pdf for PDF with automatic naming.')
pair_type_option = click.option('-P', '--pair-type', default="CC",
                                 type=click.Choice(["CC", "SC", "AC"]),
                                 help='Pair type to plot (CC/SC/AC). Default: CC')
dvvid_option   = click.option('-D', '--dvvid', default=1,
                               help='DVV aggregate config set number')



@plot.command(name='data-availability')
@click.option('-c', '--chan', default="?HZ", help="Channel, you can use the ? wildcard, e.g. '?HZ' (default) or "
                                                  "'HH?', etc.")
@show_option
@outfile_option
@click.pass_context
def plot_data_availability(ctx, chan, show, outfile):
    """Plot the data availability vs time."""
    loglevel = ctx.obj['MSNOISE_verbosity']
    from ..plots.data_availability import main
    main(chan, show, outfile, loglevel=loglevel)



@plot.command(name='station-map')
@show_option
@outfile_option
@click.pass_context
def plot_station_map(ctx, show, outfile):
    """Plot the station map."""
    from ..plots.station_map import main
    try:
        main(show, outfile)
    except ImportError as e:
        raise click.ClickException(f"{e} (pip install pygmt, or conda install "
                                   f"-c conda-forge pygmt)")


@cli.command(name='new-jobs')
@click.option('-i', '--init', is_flag=True, help='First run ? This disables '
                                                 'the check for existing jobs.')
@click.option('--nocc', is_flag=True, default=False, help='Disable the creation'
                                                          ' of CC jobs.')
@click.option(
    '--after',
    default="",
    help=(
        "Create the next runnable jobs in the workflow based on DONE jobs of the given "
        "config-set type/category (e.g. 'cc', 'stack', 'mwcs'), skipping filter steps in between. "
        "Example: 'msnoise new-jobs --after cc' will create STACK jobs from CC jobs marked D "
        "(via CC -> filter -> stack)."
    ),
)

@click.option('--force', is_flag=True, default=False,
              help='With --init: create the jobs even if the estimated outputs '
                   'do not fit on the disk.')
def new_jobs(init, nocc, after="", force=False):
    """Create jobs for new or modified data (and the next steps).

    With --init, first prints the estimated outputs (per step, uncompressed)
    and job rows against the free disk space, and stops when they clearly do
    not fit (more than 1.5 x the free space; --force to go on)."""
    if init:
        from ..core import volume as vol
        from ..core.config import get_params
        db = project_db()
        try:
            st = vol.project_status(db, get_params(db).global_.output_folder)
        except Exception as e:  # noqa: BLE001 (logged) - estimate only: never block on its bugs
            st = None
            click.echo(f"(volume estimate not available: {e})", err=True)
        if st:
            est, free = st["estimate"], st["output"]["free"]
            click.echo(f"Estimate: {est['stations']} stations, {est['pairs']} pairs, "
                       f"{est['days']} days: outputs up to {vol.human(est['bytes'])} "
                       f"(uncompressed) in ~{est.get('files', 0):,} CC files, {est['rows']:,} jobs "
                       f"(~{vol.human(est['db_bytes'])} of database); "
                       f"{vol.human(free)} free on {st['output']['mount']} "
                       f"({st['output']['fstype'] or '?'}).")
            for r in est["steps"]:
                if r["bytes"] > 0.01 * max(est["bytes"], 1):
                    click.echo(f"    {r['step']:<22} {vol.human(r['bytes']):>9}")
            if st["remaining"] > 1.5 * free and not force:   # not what is on disk
                raise click.ClickException(
                    "The estimated outputs do not fit on the disk. Free some space, "
                    "move output_folder, or reduce the volume (keep_all = N, fewer "
                    "moving stacks, cc.max_distance); --force to create the jobs anyway.")

    from ..s02_new_jobs import main
    main(init, nocc, after)


@cli.group(cls=OrderedGroup)
def cc():
    """Commands for the "Cross-Correlations" Workflow."""


@cc.command()
@click.option('--chunk-size', default=0, type=int,
              help='At most this many stations per batch (0 = all the stations '
                   'of a day, default). With FDSN/EIDA a batch is one bulk '
                   'request: bounds the request size and the memory for large '
                   'arrays, and shares a day between workers.')
@click.pass_context
def preprocess(ctx, chunk_size):
    """Run the preprocessing jobs (preprocess_N).

    Reads each station's data of a day, fills small gaps, filters, resamples
    to cc_sampling_rate and removes the instrument response (if set); writes
    one MiniSEED file per station and day. Parallel workers and verbosity are
    top-level options: 'msnoise -t 4 -v cc preprocess'.
    Documentation: https://docs.msnoise.org/latest/workflow_ccf/004b_preprocess.html
    """
    from ..s02_preprocessing import main
    run_threaded(main, ctx, chunk_size=chunk_size)


@cc.command(name='compute-cc')
@click.option('--chunk-size', default=0, type=int,
              help='About this many pairs per batch (0 = the whole day, default): '
                   'a station tile, the pairs between two blocks of '
                   '~sqrt(N) stations, so a worker reads and FFTs only those '
                   'stations. Shares a day between workers and bounds the memory '
                   '(recommended for >50 stations).')
@click.pass_context
def cc_compute_cc(ctx, chunk_size):
    """Compute the cross-correlation jobs (cc_N).

    Correlates the preprocessed traces of every pair in corr_duration windows
    for each filter (CC or PCC, whitening as set in cc), and stacks the windows
    into daily CCFs. Done days create the stack jobs.
    Documentation: https://docs.msnoise.org/latest/workflow_ccf/005_compute_cc.html
    """
    from ..s03_compute_no_rotation import main
    run_threaded(main, ctx, chunk_size=chunk_size)


@cc.command(name="stack")
@click.pass_context
def cc_stack(ctx):
    """Compute the moving stacks (stack_N jobs).

    Reference stacks are computed by 'msnoise cc refstack', which
    must run AFTER this command (it reads the Done stack days).
    Documentation: https://docs.msnoise.org/latest/workflow_ccf/006_stack.html
    """
    from ..s04_stack_mov import main
    run_threaded(main, ctx, 'mov')


@cc.command(name="refstack")
@click.pass_context
def cc_refstack(ctx):
    """Compute REF stacks for all pending refstack configset jobs.

    Reads ref_begin/ref_end from the refstack configset:

    - Absolute dates (fixed reference): writes a mean REF file to disk.

    - Negative values (rolling reference, e.g. -5): no file written; the reference is
      computed on-the-fly inside the MWCS/stretching/WCT workers.

    Documentation: https://docs.msnoise.org/latest/workflow_ccf/006c_refstack.html
    """
    from ..s04_refstack import main
    run_threaded(main, ctx)


@cc.group(name="plot", cls=SuggestGroup)
def cc_plot():
    """Commands to trigger different plots."""

# Define reusable option groups as decorator lists
def common_options(*decorators):
    """Combine multiple decorators into one."""
    def decorator(f):
        for dec in reversed(decorators):
            f = dec(f)
        return f
    return decorator


# Define individual options as reusable decorators
preprocessid_option = click.option('-p', '--preprocessid', default=1, help='Preprocessing step ID')
ccid_option = click.option('-cc', '--ccid', default=1, help='CC step ID')
filterid_option = click.option('-f', '--filterid', default=1, help='Filter ID')
stackid_option = click.option('-m', '--stackid', default=1, help='Stack step ID')
stackid_item_option = click.option('-mi', '--stackid-item', default=None, type=int, help='Mov Stack item within that Stack step ID')
refstackid_option = click.option('-rs', '--refstackid', default=1, help='REF Stack step ID')
comp_option = click.option('-c', '--comp', default="ZZ", help='Components (ZZ, ZE, NZ, 1E,...). Defaults to ZZ')


@cc.command(name="rotate")
@click.pass_context
@preprocessid_option
@ccid_option
@click.option('-f', '--filterid', default=None, type=int,
              help='Filter set (default: every filter/stack pair of the workflow)')
@click.option('-m', '--stackid', default=None, type=int,
              help='Stack set (default: every filter/stack pair of the workflow)')
@click.option('--force', is_flag=True,
              help='Rotate even if the configuration does not preserve the '
                   'relative amplitudes of Z, E and N')
def cc_rotate(ctx, preprocessid, ccid, filterid, stackid, force):
    """Rotate stacked CCF tensors into R/T components (ZR, ZT, RR, RT, TT).

    Run it after the stacks and references, before MWCS / stretching /
    wavelet. Without -f/-m it rotates every filter → stack branch of the
    workflow. Needs the full Z/E/N tensor: all 9 combinations in
    cc.components_to_compute (and components_to_compute_single_station for
    SC/AC pairs).
    """
    from ..msnoise_table_def import WorkflowLink, WorkflowStep
    from ..s04_rotate import main
    db = project_db()
    steps = {s.step_id: s for s in db.query(WorkflowStep)}
    branches = sorted(
        (steps[l.from_step_id].set_number, steps[l.to_step_id].set_number)
        for l in db.query(WorkflowLink)
        if steps[l.from_step_id].category == "filter"
        and steps[l.to_step_id].category == "stack")
    todo = [(f, m) for f, m in branches
            if (filterid is None or f == filterid) and (stackid is None or m == stackid)]
    if not todo:
        raise click.ClickException(
            "No filter → stack branch matches -f/-m. Branches: "
            + (", ".join(f"-f {f} -m {m}" for f, m in branches) or "none"))
    ok = True
    for f, m in todo:
        click.echo(f"filter_{f} → stack_{m}")
        if main(preprocess=preprocessid, cc=ccid, filter=f, stack=m,
                force=force) is False:
            ok = False
    if not ok:
        ctx.exit(1)



mwcsid_option = click.option('-w', '--mwcsid', default=1, help='MWCS config set number')
mwcsdttid_option   = click.option('-wi', '--mwcsdttid', default=1, help='MWCS-DTT config set number')
stretchingid_option = click.option('-S', '--stretchingid', default=1, help='Stretching config set number')
wctid_option        = click.option('-w', '--wctid', default=1, help='WCT config set number')
wctdttid_option     = click.option('-d', '--wctdttid', default=1, help='WCT-DTT config set number')

# Build incremental option bundles (CC side)
base_options = common_options(preprocessid_option, ccid_option, filterid_option)
stack_options = common_options(base_options, stackid_option, stackid_item_option, refstackid_option)
full_options  = common_options(stack_options, comp_option)

mwcs_options = common_options(stack_options, mwcsid_option, comp_option)
mwcsdtt_options = common_options(mwcs_options, mwcsdttid_option)



# DTT-side lineage options (preprocess -> cc -> filter -> stack -> mwcs -> mwcs_dtt)
mwcsid_option  = click.option('-w', '--mwcsid',  default=1, help='MWCS step set number')
dttid_option   = click.option('-d', '--dttid',   default=1, help='MWCS-DTT step set number')
# Full DTT lineage bundle: preprocess / cc / filter / stack / stack_item / mwcs / dtt / comp
dtt_lineage_options = common_options(
    preprocessid_option, ccid_option, filterid_option,
    stackid_option, stackid_item_option, refstackid_option,
    mwcsid_option, dttid_option, comp_option,
)

@cc_plot.command(name="distance",
                 context_settings=dict(ignore_unknown_options=True, ))
@click.option('-f', '--filterid', default=1, help='Filter ID')
@click.option('-c', '--comp', default="ZZ", help='Components (ZZ, ZE, NZ, 1E,...). Defaults to ZZ')
@click.option('-a', '--ampli', default=1.0, show_default=True,
              help='Amplification of the individual lines on the vertical axis')
@show_option
@outfile_option
@click.option('-r', '--refilter', default=None,
              help='Refilter CCFs before plotting (e.g. 4:8 for filtering CCFs '
                   'between 4.0 and 8.0 Hz. This will update the plot title.')
@click.option('--virtual-source', default=None,
              help='Virtual-source gather: only the pairs of this station '
                   '(STA, NET.STA or NET.STA.LOC), positive lags = from it')
@click.argument('extra_args', nargs=-1, type=click.UNPROCESSED,
                callback=parse_extra_args)
@click.pass_context
def cc_plot_distance(ctx, filterid, comp, ampli, show, outfile, refilter,
                     virtual_source, extra_args):
    """Plot the REFs of all pairs vs distance."""
    loglevel = ctx.obj['MSNOISE_verbosity']
    from ..plots.distance import main
    main(filterid, comp, ampli, show, outfile, refilter, virtual_source,
         loglevel=loglevel, **extra_args)


@cc_plot.command(name="interferogram",
                 context_settings=dict(ignore_unknown_options=True, ))
@click.argument('sta1')
@click.argument('sta2')
@full_options
@show_option
@outfile_option
@click.option('-r', '--refilter', default=None,
              help='Refilter CCFs before plotting (e.g. 4:8 for filtering CCFs '
                   'between 4.0 and 8.0 Hz. This will update the plot title.')
@click.argument('extra_args', nargs=-1, type=click.UNPROCESSED,
                callback=parse_extra_args)
@click.pass_context
def cc_plot_interferogram(ctx, sta1, sta2,  preprocessid, ccid, filterid, stackid, stackid_item,
                    refstackid, comp, show,
                          outfile,
                          refilter, extra_args):
    """Plot the interferogram between STA1 and STA2.

    STA1 and STA2 must be given as NET.STA.LOC.
    """
    loglevel = ctx.obj['MSNOISE_verbosity']
    from ..plots.interferogram import main
    main(sta1, sta2, preprocessid, ccid, filterid, stackid, stackid_item,
         comp, show, outfile, refilter,
         loglevel=loglevel, **extra_args)


@cc_plot.command(name="ccftime",
                 context_settings=dict(ignore_unknown_options=True, ))
@click.argument('sta1')
@click.argument('sta2')
@full_options
@click.option('-a', '--ampli', default=5.0, show_default=True,
              help='Amplification of the individual lines on the vertical axis')
@click.option('-S', '--seismic', is_flag=True, help='Seismic style: fill the space between the zero and the positive '
                                                    'wiggles')
@show_option
@outfile_option
@click.option('-e', '--envelope', is_flag=True, help='Plot envelope instead of '
                                                     'time series')
@click.option('-r', '--refilter', default=None,
              help='Refilter CCFs before plotting (e.g. 4:8 for filtering CCFs '
                   'between 4.0 and 8.0 Hz. This will update the plot title.')
@click.option("--normalize", default="individual", show_default=True,
              type=click.Choice(["individual", "common", "none"]),
              help="individual: each CCF by its max; common: all by the overall "
                   "max; none.")
@click.argument('extra_args', nargs=-1, type=click.UNPROCESSED,
                callback=parse_extra_args)
@click.pass_context
def cc_plot_ccftime(ctx, sta1, sta2, preprocessid, ccid, filterid, stackid, stackid_item,
                    refstackid, comp,
                    ampli, seismic, show, outfile, envelope, refilter,
                    normalize, extra_args):
    """Plot the CCF against time between STA1 and STA2.

    STA1 and STA2 must be given as NET.STA.LOC.
    """
    loglevel = ctx.obj['MSNOISE_verbosity']
    from ..plots.ccftime import main
    main(sta1, sta2, preprocessid, ccid, filterid, stackid, stackid_item, comp,
         ampli, seismic, show, outfile,
         envelope, refilter, normalize, loglevel=loglevel, **extra_args)


@cc_plot.command(name="spectime",
                 context_settings=dict(ignore_unknown_options=True, ))
@click.argument('sta1')
@click.argument('sta2')
@full_options
@click.option('-a', '--ampli', default=5.0, show_default=True,
              help='Amplification of the individual lines on the vertical axis')
@show_option
@outfile_option
@click.option('-r', '--refilter', default=None,
              help='Refilter CCFs before plotting (e.g. 4:8 for filtering CCFs '
                   'between 4.0 and 8.0 Hz. This will update the plot title.')
@click.argument('extra_args', nargs=-1, type=click.UNPROCESSED,
                callback=parse_extra_args)
@click.pass_context
def cc_plot_spectime(ctx, sta1, sta2, preprocessid, ccid, filterid, stackid, stackid_item,
                    refstackid, comp, ampli, show, outfile, refilter, extra_args):
    """Plot the spectrum of the CCF against time between STA1 and STA2.

    STA1 and STA2 must be given as NET.STA.LOC.
    """
    loglevel = ctx.obj['MSNOISE_verbosity']
    from ..plots.spectime import main
    main(sta1, sta2, preprocessid, ccid, filterid, stackid, stackid_item, comp,
         ampli,  show=show, outfile=outfile,
         refilter=refilter, loglevel=loglevel, **extra_args)


@cc.group(cls=OrderedGroup)
def dtt():
    """Commands for the "Delay Time / dt/t" Workflow."""


def _step_command(group, name, module, help, category=None):
    """Register ``msnoise … <name>``: run the step *module* (``main``) with ``-t``."""
    @group.command(name=name, help=help)
    @click.pass_context
    def _cmd(ctx):
        import importlib
        main = importlib.import_module(f"msnoise.{module}").main
        run_threaded(main, ctx, *([category] if category else []))
    _cmd.__name__ = f"{group.name}_{name}".replace("-", "_")
    return _cmd


_DVV_DOC = "https://docs.msnoise.org/latest/workflow_dvv/"
for _name, _module, _help in (
        ("compute-mwcs", "s05_compute_mwcs",
         "Compute the MWCS jobs (mwcs_N).\n\nDelay, error and coherence between "
         "each moving stack and the reference, in sliding lag windows (mwcs_wlen, "
         "mwcs_step) between mwcs freqmin and freqmax. Next: 'msnoise cc dtt "
         "compute-mwcs-dtt'.\nDocumentation: " + _DVV_DOC + "007_compute_mwcs.html"),
        ("compute-mwcs-dtt", "s06_compute_mwcs_dtt",
         "Compute dt/t from the MWCS results (mwcs_dtt_N).\n\nWeighted fits of the "
         "MWCS delays against lag in the coda window (dtt_minlag, dtt_width; limits "
         "dtt_mincoh, dtt_maxerr_cycles, dtt_maxdtt), with and without intercept. "
         "Next: 'msnoise cc dtt dvv compute-mwcs-dtt-dvv'.\nDocumentation: "
         + _DVV_DOC + "008_compute_dtt.html"),
        ("compute-stretching", "s10_stretching",
         "Compute the stretching jobs (stretching_N).\n\ndv/v of each moving stack "
         "from the stretch of the reference coda that best matches it "
         "(stretching_max, stretching_nsteps, lag window). Next: 'msnoise cc dtt dvv "
         "compute-stretching-dvv'.\nDocumentation: " + _DVV_DOC + "011_compute_stretching.html"),
        ("compute-spectro", "s11_spectro",
         "Compute the spectroscopy jobs (spectro_N).\n\ndf/f of each moving stack "
         "from the fluctuations of its amplitude spectrum against the reference "
         "(spectro_qmin…spectro_qmax, spectro_freqmin…spectro_freqmax). Next: 'msnoise "
         "cc dtt dvv compute-spectro-dvv'.\nDocumentation: " + _DVV_DOC + "013_compute_spectro.html"),
        ("compute-wct", "s08_compute_wct",
         "Compute the wavelet coherence jobs (wavelet_N).\n\nWavelet coherence "
         "between each moving stack and the reference: delay per frequency and lag. "
         "With wct_compute_dtt = Y (default) also the dt/t of every wavelet_dtt set, "
         "in the same pass. Next: 'msnoise cc dtt dvv compute-wavelet-dtt-dvv'.\n"
         "Documentation: " + _DVV_DOC + "010_compute_wct.html"),
        ("compute-wct-dtt", "s09_compute_wct_dtt",
         "Compute dt/t from the wavelet results (wavelet_dtt_N).\n\nOnly needed when "
         "wct_compute_dtt = N (the wavelet step stored the WCT arrays): dt/t per "
         "frequency in the coda window.\nDocumentation: " + _DVV_DOC + "010b_compute_wct_dtt.html")):
    _step_command(dtt, _name, _module, _help)

@dtt.group(name="plot", cls=SuggestGroup)
def dtt_plot():
    """Commands to trigger different plots."""


@dtt.group(name="dvv", cls=SuggestGroup)
def dtt_dvv():
    """Commands for dv/v aggregation across station pairs."""


for _cat, _label, _extra in (
        ("mwcs_dtt_dvv", "MWCS", ""), ("stretching_dvv", "Stretching", ""),
        ("spectro_dvv", "Spectroscopy (df/f)", ""),
        ("wavelet_dtt_dvv", "WCT", "\n\nThe dv/v of each pair is the mean or median "
         "over dvv_freqmin…dvv_freqmax.")):
    _step_command(dtt_dvv, f"compute-{_cat.replace('_', '-')}", "s07_compute_dvv",
                  f"Aggregate {_label} dv/v across station pairs ({_cat} step).{_extra}"
                  f"\nDocumentation: {_DVV_DOC}009_compute_dvv.html", category=_cat)


@dtt_dvv.group(name="plot", cls=SuggestGroup)
def dtt_dvv_plot():
    """Commands to plot aggregated dv/v results."""


@dtt_dvv_plot.command(name="mwcs-dvv")
@mwcsdtt_options
@dvvid_option
@pair_type_option
@show_option
@outfile_option
@click.pass_context
def dtt_dvv_plot_mwcs(ctx, preprocessid, ccid, filterid, stackid, stackid_item,
                      refstackid, mwcsid, mwcsdttid, dvvid, comp, pair_type, show, outfile):
    """Plot dv/v from MWCS-DTT aggregate. Requires mwcs_dtt_dvv step."""
    loglevel = ctx.obj['MSNOISE_verbosity']
    from ..plots.mwcs_dtt_dvv import main
    from ..plots import NothingToPlot
    try:
        main(preprocessid, ccid, filterid, stackid, stackid_item, refstackid,
             mwcsid, mwcsdttid, dvvid=dvvid, components=comp,
             pair_type=pair_type, show=show, outfile=outfile, loglevel=loglevel)
    except NothingToPlot as e:
        raise click.ClickException(str(e))


@dtt_dvv_plot.command(name="stretching-dvv")
@filterid_option
@click.option('-rs', '--refstackid', default=None, type=int,
              help='REF stack config set number (default: the first lineage found)')
@stretchingid_option
@dvvid_option
@comp_option
@click.option('-m', '--mov-stack', default=0, help='Plot specific mov stack (1-based index, 0=all)')
@pair_type_option
@show_option
@outfile_option
@click.pass_context
def dtt_dvv_plot_stretching(ctx, mov_stack, comp, filterid, refstackid, stretchingid,
                             dvvid, pair_type, show, outfile):
    """Plot dv/v from Stretching aggregate. Requires stretching_dvv step."""
    loglevel = ctx.obj['MSNOISE_verbosity']
    from ..plots.stretching_dvv import main
    from ..plots import NothingToPlot
    try:
        main(mov_stackid=mov_stack, components=comp, filterid=filterid,
             refstackid=refstackid,
             stretchingid=stretchingid, dvvid=dvvid, pair_type=pair_type,
             show=show, outfile=outfile, loglevel=loglevel)
    except NothingToPlot as e:
        raise click.ClickException(str(e))


@dtt_dvv_plot.command(name="wavelet-dvv")
@filterid_option
@click.option('-rs', '--refstackid', default=None, type=int,
              help='REF stack config set number (default: the first lineage found)')
@comp_option
@click.option('-m', '--mov-stack', default=0, help='Plot specific mov stack (1-based index, 0=all)')
@wctid_option
@wctdttid_option
@dvvid_option
@pair_type_option
@click.option('-v', '--visualize', default="timeseries",
              type=click.Choice(["timeseries", "heatmap"]),
              help='Plot style: timeseries (uses dvv aggregate) or heatmap (uses per-pair data)')
@show_option
@outfile_option
@click.pass_context
def dtt_dvv_plot_wct(ctx, filterid, refstackid, comp, mov_stack, wctid, wctdttid, dvvid,
                     pair_type, visualize, show, outfile):
    """Plot dv/v from WCT-DTT aggregate. Use -v heatmap for the dt/t (= −dv/v) of one pair against frequency."""
    loglevel = ctx.obj['MSNOISE_verbosity']
    from ..plots.wavelet_dtt_dvv import main
    from ..plots import NothingToPlot
    try:
        main(mov_stackid=mov_stack, components=comp, filterid=filterid,
             refstackid=refstackid, wctid=wctid, dttid=wctdttid, dvvid=dvvid, pair_type=pair_type,
             visualize=visualize, show=show, outfile=outfile, loglevel=loglevel)
    except NothingToPlot as e:
        raise click.ClickException(str(e))




@dtt_plot.command(name='mwcs')
@click.argument('sta1')
@click.argument('sta2')
@dtt_lineage_options
@show_option
@outfile_option
@click.pass_context
def dtt_plot_mwcs(ctx, sta1, sta2, preprocessid, ccid, filterid, stackid,
                  stackid_item, refstackid, mwcsid, dttid, comp, show, outfile):
    """Plot the MWCS dt and coherence images for a station pair.

    STA1 and STA2 must be provided as NET.STA.LOC. Lineage: -p preprocess, -cc
    cc, -f filter, -m stack, -mi stack_item, -w mwcs.
    """
    loglevel = ctx.obj['MSNOISE_verbosity']
    from ..plots.mwcs import main
    main(sta1, sta2,
         preprocessid=preprocessid, ccid=ccid, filterid=filterid,
         stackid=stackid, stackid_item=stackid_item or 1, refstackid=refstackid,
         mwcsid=mwcsid, mwcsdttid=dttid,
         components=comp, show=show, outfile=outfile, loglevel=loglevel)


@dtt_plot.command(name="mwcs-dtt-day")
@click.argument('sta1')
@click.argument('sta2')
@click.argument('day')
@dtt_lineage_options
@show_option
@outfile_option
@click.pass_context
def dtt_plot_dtt(ctx, sta1, sta2, day, preprocessid, ccid, filterid,
                 stackid, stackid_item, refstackid, mwcsid, dttid, comp, show,
                 outfile):
    """Plot dt against t (scatter + regression) for a single day.

    STA1, STA2: NET.STA.LOC. DAY: YYYY-MM-DD. Lineage: -p preprocess, -cc cc,
    -f filter, -m stack, -mi stack_item, -w mwcs, -d dtt.
    """
    loglevel = ctx.obj['MSNOISE_verbosity']
    from ..plots.dtt import main
    main(sta1, sta2, filterid=filterid, components=comp, day=day,
         preprocessid=preprocessid, ccid=ccid, stackid=stackid,
         stackid_item=stackid_item or 1, refstackid=refstackid,
         mwcsid=mwcsid, mwcsdttid=dttid,
         show=show, outfile=outfile, loglevel=loglevel)


@dtt_plot.command(name='mwcs-dtt-timing')
@click.option('-f', '--filterid', default=1, help='Filter ID')
@click.option('-rs', '--refstackid', default=None, type=int,
              help='REF stack config set number (default: the first lineage found)')
@click.option('-w', '--mwcsid', default=1, help='MWCS step set number')
@click.option('-d', '--dttid', default=1, help='MWCS-DTT step set number')
@click.option('-c', '--comp', default="ZZ", help='Components (ZZ, ZR,...). Defaults to ZZ')
@click.option('-m', '--mov-stack', default=0, help='Plot specific mov stack (1-based index, 0=all)')
@click.option('-p', '--pair', default=None,
              help='Highlight a specific pair (NET.STA.LOC:NET.STA.LOC)', multiple=True)
@click.option('-M', '--dttname', default="m",
              help='DTT column: m (slope=dt/t) or m0 (zero-intercept)')
@show_option
@outfile_option
@click.pass_context
def dtt_plot_mwcs_timing(ctx, mov_stack, comp, dttname, filterid, refstackid, mwcsid, dttid,
                         pair, show, outfile):
    """Plot the network-mean dt/t time series from MWCS-DTT results.

    Optionally highlight specific pairs with -p NET.STA.LOC:NET.STA.LOC.
    """
    loglevel = ctx.obj['MSNOISE_verbosity']
    from ..plots.timing import main
    main(mov_stackid=mov_stack, dttname=dttname, components=comp,
         filterid=filterid, refstackid=refstackid, mwcsid=mwcsid, dttid=dttid,
         pairs=list(pair), show=show, outfile=outfile, loglevel=loglevel)


# PLOT GROUP
#


@cli.group(name="stats", cls=OrderedGroup)
def stats_group():
    """Single-station noise statistics: PSD, PSD RMS, amplitude (the counterpart of ``cc``)."""


@stats_group.command(name='compute-psd')
@click.option('--chunk-size', default=0, type=int,
              help='Max stations to process per worker per day (0 = all, default). '
                   'Set >0 to share a day across multiple parallel workers '
                   'without write conflicts (recommended for >50 stations).')
@click.pass_context
def qc_compute_psd(ctx, chunk_size):
    """Compute the PSD jobs (psd_N), saved as NetCDF files.

    Probabilistic PSDs (ObsPy PPSD) per station, channel and day, from the
    days that new_jobs found new or modified.
    Documentation: https://docs.msnoise.org/latest/workflow_psd/009_compute_psd.html
    """
    from ..s20_psd_compute import main
    run_threaded(main, ctx, chunk_size=chunk_size)




@stats_group.command(name='plot-psd')
@click.argument('seed_id')
@click.option('--psd-id', default=1, show_default=True, type=int,
              help='psd config set number')
@click.option('--period-lim', default=None,
              help='Period range MIN:MAX in seconds (default: the data range)')
@click.option('-o', '--outfile', default=None, help='Save the figure to this file')
@show_option
@click.pass_context
def qc_plot_psd(ctx, seed_id, psd_id, period_lim, outfile, show):
    """Plot the PSD percentiles and spectrogram of SEED_ID.

    SEED_ID: NET.STA.LOC.CHAN, from the psd_N NetCDF outputs.
    """
    from ..plots.ppsd import main
    lim = None
    if period_lim:
        try:
            lim = tuple(float(v) for v in period_lim.split(":"))
        except ValueError:
            raise click.BadParameter("use MIN:MAX, e.g. 0.1:50", param_hint="--period-lim")
    main(seed_id, psd_id=psd_id, period_lim=lim, show=show,
         outfile=outfile, loglevel=ctx.obj.get('MSNOISE_verbosity', 'INFO'))


@stats_group.command(name='compute-psd-rms')
@click.pass_context
def qc_compute_rms(ctx):
    """Compute the RMS in frequency bands from the PSDs (psd_rms_N).

    Documentation: https://docs.msnoise.org/latest/workflow_psd/010_compute_psd_rms.html
    """
    from ..s21_psd_compute_rms import main
    run_threaded(main, ctx)


@stats_group.command(name='compute-amplitude')
@click.option('--chunk-size', default=0, type=int,
              help='Max stations to process per worker per day (0 = all, default).')
@click.pass_context
def stats_compute_amplitude(ctx, chunk_size):
    """Compute the amplitude jobs (amplitude_N): band envelopes and amplitude distributions.

    Opt-in step: 'msnoise config create-set amplitude' first.
    Documentation: https://docs.msnoise.org/latest/workflow_psd/020_compute_amplitude.html
    """
    from ..s22_amplitude_compute import main
    run_threaded(main, ctx, chunk_size=chunk_size)


@stats_group.command(name='plot-amplitude')
@click.argument('seed_id')
@click.option('--amplitude-id', default=1, show_default=True, type=int,
              help='amplitude config set number')
@click.option('--type', '-t', 'plot_type', default='all', show_default=True,
              type=click.Choice(['envelope', 'classes', 'fractions', 'all', 'timeseries',
                                 'clockplot', 'hourmap', 'gridmap', 'dailyplot', 'seasonal',
                                 'calendar', 'decomposition', 'breaks', 'periodogram',
                                 'overview']),
              help='Panel(s): envelopes (RSAM per band), noise classes, daily class fractions; '
                   'or a time-series plot of the RSAM of --band (clockplot, gridmap, seasonal, …)')
@click.option('--band', default=None, help='Stats band of the classes and fractions, or envelope '
              'band of the time-series plots (e.g. 1-5); default: the first')
@click.option('--timezone', '-z', default='UTC', show_default=True,
              help='Local time of the time-series plots (e.g. Europe/Brussels)')
@click.option('--split-date', default=None, help='Before/after date of the time-series plots')
@click.option('--start', default=None, help='First day YYYY-MM-DD')
@click.option('--end', default=None, help='Last day YYYY-MM-DD')
@click.option('--window', default='10min', show_default=True,
              help='Window of the envelopes (pandas offset: 1min, 10min, 1h)')
@click.option('-o', '--outfile', default=None, help='Save the figure to this file')
@show_option
@click.pass_context
def stats_plot_amplitude(ctx, seed_id, amplitude_id, plot_type, band, timezone, split_date,
                         start, end, window, outfile, show):
    """Plot the envelopes, noise classes and class fractions of SEED_ID.

    SEED_ID: NET.STA.LOC.CHAN, from the amplitude_N outputs.
    Documentation: https://docs.msnoise.org/latest/workflow_psd/020b_plot_amplitude.html
    """
    from ..plots.amplitude import main
    main(seed_id, amplitude_id=amplitude_id, plot_type=plot_type, band=band,
         start=start, end=end, window=window, show=show, outfile=outfile,
         time_zone=timezone, split=split_date,
         loglevel=ctx.obj.get('MSNOISE_verbosity', 'INFO'))


@stats_group.command(name='plot-sara')
@click.argument('seed_a')
@click.argument('seed_b')
@click.option('--band', required=True, help='Envelope band, e.g. 5-15')
@click.option('--amplitude-id', default=1, show_default=True, type=int,
              help='amplitude config set number')
@click.option('--start', default=None, help='First day YYYY-MM-DD')
@click.option('--end', default=None, help='Last day YYYY-MM-DD')
@click.option('--window', default='10min', show_default=True,
              help='Window of the envelopes before the ratio (pandas offset)')
@click.option('--normalise', default='median', show_default=True,
              type=click.Choice(['median', 'none']),
              help='median: each envelope divided by its median over the period')
@click.option('-o', '--outfile', default=None, help='Save the figure to this file')
@show_option
@click.pass_context
def stats_plot_sara(ctx, seed_a, seed_b, band, amplitude_id, start, end, window,
                    normalise, outfile, show):
    """Plot the seismic amplitude ratio SEED_A / SEED_B of one envelope band.

    Documentation: https://docs.msnoise.org/latest/workflow_psd/020b_plot_amplitude.html
    """
    from ..plots.amplitude import main_sara
    main_sara(seed_a, seed_b, band, amplitude_id=amplitude_id, start=start, end=end,
              window=window, normalise=None if normalise == 'none' else normalise,
              show=show, outfile=outfile,
              loglevel=ctx.obj.get('MSNOISE_verbosity', 'INFO'))


@stats_group.command(name='plot-psd-rms')
@click.argument('seed_ids', nargs=-1, required=False, metavar='[SEED_ID...]')
@click.option('--psd-id', default=1, show_default=True, type=int,
              help='Config-set number for the psd step (matches psd_N in workflow)')
@click.option('--psd-rms-id', default=1, show_default=True, type=int,
              help='Config-set number for the psd_rms step (matches psd_rms_N in workflow)')
@click.option('--type', '-t', 'plot_type', default='timeseries', show_default=True,
              type=click.Choice(['timeseries', 'clockplot', 'hourmap',
                                  'gridmap', 'dailyplot', 'seasonal', 'calendar',
                                  'decomposition', 'breaks', 'periodogram', 'overview',
                                  'all'],
                                case_sensitive=False),
              help='Plot type (how to read them: the time-series guide)')
@click.option('--band', '-b', default=None,
              help='Frequency band label, e.g. "1.0-10.0" (default: first available)')
@click.option('--scale', default=None, type=float,
              help='Amplitude scale factor applied before display. Default: from the '
                   'unit of the files (1e9: m to nm; 1: counts)')
@click.option('--unit', '-u', default=None,
              help='Amplitude unit label. Default: from the files '
                   '(nm, nm/s, nm/s² or counts)')
@click.option('--timezone', '-z', default='UTC', show_default=True,
              help='Time zone for local-time plots (e.g. Europe/Brussels)')
@click.option('--day-start', default=7.0, show_default=True, type=float,
              help='Start of daytime in decimal hours (local time), e.g. 7.0 = 07:00')
@click.option('--day-end', default=19.0, show_default=True, type=float,
              help='End of daytime in decimal hours (local time), e.g. 19.0 = 19:00')
@click.option('--split-date', default=None,
              help='ISO date (YYYY-MM-DD) for before/after split (clockplot, dailyplot, seasonal, overview)')
@click.option('--annotate', '-a', default=None,
              help='Event annotations as DATE=LABEL,DATE=LABEL')
@click.option('--resample-freq', '-R', default='auto', show_default=True,
              help='Pandas offset string for time-bin resampling '
                   '(e.g. "1h", "2h"); auto = the PSD segment step, never finer')
@click.option('--agg-func', '-A', default='mean', show_default=True,
              help='Aggregation method for each resampled bin: '
                   'mean, median, max, min, std, sum, or any pandas agg string.  '
                   'Default: mean')
@click.option('--outfile', '-o', default=None,
              help='File name of the figure; with -t all, the plot type is appended to each.')
@show_option
@click.pass_context
def qc_plot_psd_rms(ctx, seed_ids, psd_id, psd_rms_id, plot_type, band, scale, unit,
                    timezone, day_start, day_end, split_date, annotate,
                    resample_freq, agg_func, outfile, show):
    """Plot PSD-RMS results: time-series, clock plots, hour-maps, grid-maps.

    SEED_ID can be zero or more SEED identifiers (NET.STA.LOC.CHAN).  When
    omitted, all stations found on disk for the given psd/psd_rms lineage are
    plotted.  Uses MSNoiseResult for lineage-correct path resolution.

    \b
        msnoise stats plot-psd-rms BE.UCC..HHZ
        msnoise stats plot-psd-rms                           # all stations
        msnoise stats plot-psd-rms BE.UCC..HHZ BE.MEM..HHZ --type timeseries
        msnoise stats plot-psd-rms BE.UCC..HHZ --type clockplot --timezone Europe/Brussels
        msnoise stats plot-psd-rms BE.UCC..HHZ --type all --outfile noise.pdf
        msnoise stats plot-psd-rms --psd-id 2 --psd-rms-id 2 BE.UCC..HHZ
        msnoise stats plot-psd-rms BE.UCC..HHZ --day-start 8 --day-end 20
        msnoise stats plot-psd-rms BE.UCC..HHZ --day-start 0 --day-end 24  # disable
        msnoise stats plot-psd-rms BE.UCC..HHZ --resample-freq 1h --agg-func median
        msnoise stats plot-psd-rms BE.UCC..HHZ -R 15min -A max
    """
    import matplotlib
    if not show:
        matplotlib.use('Agg')
    from ..plots.psd_rms import main as plot_main

    annotations = {}
    if annotate:
        for pair in annotate.split(','):
            date_str, _, label = pair.partition('=')
            annotations[date_str.strip()] = label.strip()

    loglevel = ctx.obj['MSNOISE_verbosity']
    plot_main(
        seed_ids=list(seed_ids),
        psd_id=psd_id,
        psd_rms_id=psd_rms_id,
        plot_type=plot_type,
        band=band,
        scale=scale,
        unit=unit,
        time_zone=timezone,
        day_start=day_start,
        day_end=day_end,
        resample_freq=resample_freq,
        agg_func=agg_func,
        split_date=split_date,
        annotations=annotations or None,
        outfile=outfile,
        show=show,
        loglevel=loglevel,
    )




class PluginGroup(SuggestGroup):
    """The commands of the plugins listed in ``global.plugins``, read on first use."""

    _loaded = False

    def _load(self):
        if self._loaded:
            return
        self._loaded = True
        try:
            db = connect()
            names = get_config(db, "plugins")
            db.close()
        except DBConfigNotFoundError:
            return
        if not names:
            return
        from importlib.metadata import entry_points
        names = names.split(",")
        for ep in entry_points(group='msnoise.plugins.commands'):
            if ep.value.split(".")[0] in names:
                self.add_command(ep.load())

    def list_commands(self, ctx):
        self._load()
        return super().list_commands(ctx)

    def get_command(self, ctx, name):
        self._load()
        return super().get_command(ctx, name)


@cli.group(cls=PluginGroup)
def plugin():
    """Commands added by the plugins listed in global.plugins."""


@cli.group(cls=OrderedGroup)
def utils():
    """Command group for smaller tools."""

@utils.command(name="bugreport")
@click.option('-s', '--sys', is_flag=True, help='System Info')
@click.option('-m', '--modules', is_flag=True, help='Modules Info')
@click.option('-e', '--env', is_flag=True, help='Environment Info')
@click.option('-a', '--all', is_flag=True, help='All Info')
@click.pass_context
def utils_bugreport(ctx, sys, modules, env, all):
    """Print system and package information for bug reports."""
    click.echo('Let\'s Bug Report MSNoise !')
    from ..bugreport import main
    main(sys, modules, env, all)


@utils.command(name="test")
@click.option('-p', '--prefix', default="", help='Prefix for tables')
@click.option('--fast', default=False, is_flag=True,
              help='Run the fast smoke test suite (no real data needed)')
def utils_test(prefix, fast):
    """Run the test suite in a temporary folder.

    --fast: the workflow smoke tests with stub compute functions (no data,
    a few seconds).
    """
    import matplotlib.pyplot as plt
    try:
        import pytest
    except ImportError:
        raise click.ClickException("msnoise utils test needs pytest and "
                                   "pytest-order: pip install msnoise[test]")
    plt.switch_backend("agg")

    os.environ["PREFIX"] = prefix
    test_dir = os.path.join(os.path.dirname(__file__), '..', 'test')
    if fast:
        args = ['-s', '-v', '--log-cli-level=WARNING',
                os.path.join(test_dir, 'test_smoke.py')]
    else:
        args = ['-s', '--log-cli-level=WARNING', os.path.join(test_dir, 'tests.py')]
    exit_code = pytest.main(args)
    if exit_code != 0:
        print("Tests failed.")
        sys.exit(int(exit_code))

@utils.command(name="export-params")
@click.option('-l', '--lineage', required=True, type=str,
              help='Lineage, e.g. "preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1"')
@click.option('-o', '--output', default=None, type=str,
              help='Output YAML path (default: params_<lineage>.yaml in current dir)')
@click.pass_context
def utils_export_params(ctx, lineage, output):
    """Export the full layered parameter chain for a lineage to YAML.

    One block per config category in lineage order.

    Example::

        msnoise utils export-params -l preprocess_1/cc_1/filter_1/stack_1
    """
    from ..core.config import get_params, get_merged_params_for_lineage
    from ..core.workflow import lineage_str_to_steps

    db = project_db()
    orig_params = get_params(db)
    lin_str = lineage

    steps = lineage_str_to_steps(db, lin_str, sep="/", strict=False)
    _, lineage_names, params = get_merged_params_for_lineage(db, orig_params, {}, steps)

    out_path = output or f"params_{lin_str.replace('/', '_')}.yaml"
    params.to_yaml(out_path)
    click.echo(f"Exported params for lineage '{lin_str}' -> {out_path}")



@utils.command(name="export-dvv")
@click.option("-l", "--lineage", required=True, type=str,
              help="Lineage ending at a dv/v step")
@click.option("--pair-type",  default="CC", show_default=True,
              help="CC (between stations), SC, AC or ALL.")
@click.option("--components", default=None, type=str,
              help="Component to export (e.g. ZZ). Default: all.")
@click.option("--mov-stack",  default=None, type=str,
              help="Moving stack as window_step (e.g. 1D_1D). Default: all.")
@click.option("-o", "--output", default=".", type=str, show_default=True,
              help="Output directory (or full .nc path for a single export)")
@click.pass_context
def utils_export_dvv(ctx, lineage, pair_type, components, mov_stack, output):
    """Export dv/v time series as NetCDF with embedded parameter provenance.

    Each file holds the dv/v statistics (mean, std, median, n_pairs,
    weighted/trimmed variants) on a ``times`` dimension, with the parameter
    chain as a global YAML attribute (``msnoise_params``).

    Examples::

        msnoise utils export-dvv \\
            -l preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/mwcs_dtt_1/mwcs_dtt_dvv_1

        msnoise utils export-dvv \\
            -l preprocess_1/cc_1/filter_1/stack_1/refstack_1/stretching_1/stretching_dvv_1 \\
            --components ZZ --output /data/release/
    """
    from ..core.workflow import lineage_str_to_steps
    from ..results import MSNoiseResult

    db = project_db()
    lin_str = lineage

    steps      = lineage_str_to_steps(db, lin_str, sep="/", strict=False)
    step_names = [s.step_name for s in steps]
    if not steps or not steps[-1].category.endswith("_dvv"):
        from ..msnoise_table_def import Job, Lineage, WorkflowStep
        avail = sorted({l for (l,) in db.query(Lineage.lineage_str)
                        .select_from(Job)
                        .join(Lineage, Job.lineage_id == Lineage.lineage_id)
                        .join(WorkflowStep, Job.step_id == WorkflowStep.step_id)
                        .filter(WorkflowStep.category.like("%_dvv"),
                                Job.flag == "D")})
        raise click.ClickException(
            f"'{lin_str}' does not end at a dv/v step. Computed dv/v "
            f"lineages:\n  "
            + ("\n  ".join(avail) or "none"))
    result     = MSNoiseResult(db, step_names)

    ms_tuple = None
    if mov_stack:
        parts_ms = mov_stack.split("_", 1)
        if len(parts_ms) == 2:
            ms_tuple = tuple(parts_ms)
        else:
            raise click.BadParameter(
                f"--mov-stack must be window_step (e.g. 1D_1D), got {mov_stack!r}")

    written = result.export_dvv(
        output,
        pair_type=pair_type,
        components=components,
        mov_stack=ms_tuple,
    )
    for fpath in written:
        click.echo(f"Written: {fpath}")





@utils.command(name="create-jobs")
@click.argument("category", type=click.Choice(["preprocess", "psd", "amplitude"]))
@click.option("--date", default=None, type=str,
              help="Single date to create jobs for (YYYY-MM-DD).")
@click.option("--date-range", "date_range", nargs=2, default=(None, None), type=str,
              metavar="START END",
              help="Date range: START END (inclusive, YYYY-MM-DD).")
@click.option("--set-number", default=1, type=int,
              help="Config set number of the step (default 1).")
def utils_create_jobs(category, date, date_range, set_number):
    """Create preprocess, psd or amplitude jobs for dates, without scan_archive.

    FDSN/EIDA stations get a job for every date (the worker downloads);
    local archives only where the availability table has files.

    Examples::

        msnoise utils create-jobs preprocess --date 2026-03-28
        msnoise utils create-jobs psd --date-range 2026-01-01 2026-03-28
    """
    import datetime
    from ..core.workflow import create_day_jobs

    if bool(date) == bool(any(date_range)):
        raise click.UsageError("Give --date or --date-range START END.")
    if date:
        dates = [date]
    else:
        d0, d1 = (datetime.date.fromisoformat(d) for d in date_range)
        dates = [(d0 + datetime.timedelta(days=i)).isoformat()
                 for i in range((d1 - d0).days + 1)]
    db = project_db()
    try:
        created, skipped = create_day_jobs(db, category, dates, set_number)
    except ValueError as e:
        raise click.ClickException(str(e))
    click.echo(f"Created {created} {category} T job(s) across {len(dates)} day(s) "
               f"({skipped} skipped: no availability record for local sources).")


@utils.command(name="import-stationxml")
@click.argument("sources", nargs=-1, required=True)
@click.option("--data-source-id", "-d", default=None, type=int,
              help="DataSource ID to assign to imported stations (default: project default).")
@click.option("--no-save", is_flag=True, default=False,
              help="Do NOT save the inventory to response_path after import.")
@click.option("--stations", "-s", default=None,
              help="NET.STA wildcards to import, comma separated "
                   "(e.g. 'BE.UCC,BE.M*'). Default: all.")
@click.option("--channels", "-c", default=None,
              help="Channel wildcard, e.g. 'HH?'. Default: all.")
@click.option("--only-existing", is_flag=True, default=False,
              help="Only update stations already in the project "
                   "(e.g. added with 'msnoise station add').")
@click.pass_context
def utils_import_stationxml(ctx, sources, data_source_id, no_save, stations,
                            channels, only_existing):
    """Import stations from StationXML files, folders or FDSN URLs.

    SOURCES: one or more local files, folders (all *.xml inside) or URLs
    (e.g. an FDSN station web service query with level=response).

    The parsed inventory is written to the project's ``response_path``
    directory by default, making instrument responses immediately available
    to the preprocessing step.  Use --no-save to skip this.

    --stations, --channels and --only-existing limit what is imported and
    saved. A channel/location selection made by hand is kept.

    \b
    Examples:
      msnoise utils import-stationxml inventory.xml
      msnoise utils import-stationxml resp/*.xml
      msnoise utils import-stationxml resp/
      msnoise utils import-stationxml https://eida.ethz.ch/fdsnws/station/1/query?...
      msnoise utils import-stationxml inventory.xml --data-source-id 2 --no-save
      msnoise utils import-stationxml big.xml -s "BE.UCC,BE.M*" -c "HH?"
      msnoise utils import-stationxml big.xml --only-existing
    """
    from ..core.stations import import_stationxml

    import glob as _glob
    expanded = []
    for src in sources:
        if os.path.isdir(src):
            found = sorted(_glob.glob(os.path.join(src, "*.xml")))
            if not found:
                click.echo(f"⚠ No *.xml file in folder {src}", err=True)
            expanded.extend(found)
        else:
            expanded.append(src)
    db = project_db()
    n_fail = tot_c = tot_u = 0
    for source in expanded:
        try:
            created, updated, saved_path = import_stationxml(
                db, source,
                data_source_id=data_source_id,
                save_to_response_path=not no_save,
                stations=stations.split(",") if stations else None,
                channels=channels,
                only_existing=only_existing,
            )
            tot_c += created
            tot_u += updated
            if not created + updated and (stations or channels
                                          or only_existing):
                click.echo(f"· {source}: no station matches the filters.")
                continue
            click.echo(f"✓ {source}: {created} station(s) created, {updated} updated."
                       + (f" Saved to {saved_path}." if saved_path else ""))
        except Exception as exc:  # noqa: BLE001 (logged)
            db.rollback()
            n_fail += 1
            click.echo(f"✗ {source}: import failed: {exc}", err=True)
    if len(expanded) > 1:
        click.echo(f"Total: {tot_c} created, {tot_u} updated, {n_fail} failed "
                   f"({len(expanded)} source(s)).")
    if not no_save and tot_c + tot_u and not get_config(db, "response_path"):
        click.echo("  (Inventories not saved — response_path not configured.)")
    if n_fail:
        ctx.exit(1)





@utils.group(name="hpc", cls=OrderedGroup)
def utils_hpc():
    """Run the workflow on an HPC cluster (PBS Pro / OpenPBS job arrays)."""


@utils_hpc.command(name="script")
@click.option("-o", "--output-dir", default="hpc", show_default=True,
              help="Folder for the job files, submit.sh, cancel.sh and logs.")
@click.option("--max-tasks", default=100, show_default=True,
              help="Array size of each step (single-core tasks).")
@click.option("--tasks", multiple=True, metavar="CATEGORY=N",
              help="Array size of one step, e.g. --tasks preprocess=50 "
                   "(fewer FDSN downloads at once). Repeatable.")
@click.option("--mem", multiple=True, metavar="[CATEGORY=]MEM",
              help="Memory per task, default 2gb; CATEGORY=MEM for one step.")
@click.option("--walltime", multiple=True, metavar="[CATEGORY=]HH:MM:SS",
              help="Walltime per task, default 04:00:00; CATEGORY=… for one step.")
@click.option("-q", "--queue", default=None, help="PBS queue (#PBS -q).")
@click.option("-A", "--account", default=None, help="PBS account (#PBS -A).")
@click.option("--directive", multiple=True, metavar="LINE",
              help="Extra '#PBS LINE' in every job file. Repeatable.")
@click.option("--setup", default=None, type=click.Path(exists=True),
              help="File sourced by every job (conda, modules, .profile).")
@click.option("--next-ncpus", default=1, show_default=True,
              help="Cores of the job that ends each step (finishes the jobs "
                   "of killed tasks, creates the next jobs).")
@click.option("--from", "from_category", default=None, metavar="CATEGORY",
              help="Start at this step (as run-workflow --from).")
@click.option("--until", "until_category", default=None, metavar="CATEGORY",
              help="Stop after this step (as run-workflow --until).")
@click.option("--chunk-size", default=0, show_default=True,
              help="As run-workflow --chunk-size.")
@click.option("--no-new-jobs", is_flag=True,
              help="submit.sh does not run 'msnoise new-jobs' first.")
@click.option("--force", is_flag=True,
              help="Write arrays even on SQLite (unsafe with many workers).")
def utils_hpc_script(output_dir, max_tasks, tasks, mem, walltime, queue,
                     account, directive, setup, next_ncpus, from_category,
                     until_category, chunk_size, no_new_jobs, force):
    """Write the PBS job files of the workflow: one array per step.

    \b
      msnoise utils hpc script --max-tasks 500 --tasks preprocess=50 \\
          --mem cc=3gb --walltime 02:00:00 --setup ~/.profile
      bash hpc/submit.sh          # on the login node
      msnoise utils hpc status    # progress
      bash hpc/cancel.sh          # delete the whole chain
      msnoise utils hpc report    # peak memory, time per job → next --mem/--walltime

    The steps of 'msnoise utils run-workflow' become PBS jobs submitted at
    once, each waiting for the previous one: per step an array of
    single-core workers, then one job that finishes the jobs of killed
    tasks (walltime) and creates the next step's jobs. Logs: hpc/logs/.
    """
    import shutil
    from ..core.db import read_db_inifile
    from ..core.hpc import (array_sizes, parse_per_step, preflight,
                            write_pbs_chain)
    from ..core.workflow import run_workflow_plan
    tech = int(read_db_inifile().tech)
    n_max = max([max_tasks] + [int(v) for v in parse_per_step(tasks, 0)[1].values()])
    if tech == 1 and n_max > 1 and not force:
        raise click.ClickException(
            "SQLite: hundreds of workers on one database file (on a shared "
            "file system) corrupt it or lock up. Use PostgreSQL (MSNoiseDB) "
            "or MySQL, or --max-tasks 1 (one job per step, 'msnoise -t N' "
            "inside), or --force.")
    session = project_db()
    try:
        plan = run_workflow_plan(session, threads=1, hpc=True,
                                 from_category=from_category,
                                 until_category=until_category,
                                 chunk_size=chunk_size)
    except ValueError as e:
        raise click.BadParameter(str(e))
    if not plan:
        raise click.ClickException("No runnable steps in the workflow.")
    exe = shutil.which("msnoise") or str(
        __import__("pathlib").Path(sys.executable).parent / "msnoise")
    mem_d, mem_p = parse_per_step(mem, "2gb")
    wt_d, wt_p = parse_per_step(walltime, "04:00:00")
    task_n = {k: int(v) for k, v in parse_per_step(tasks, 0)[1].items()}
    sizes = array_sizes(plan, max_tasks, task_n)
    warns, est = preflight(session, plan, sizes, tech, mem=mem_d, mem_per=mem_p)
    click.echo(f"{'step':<20}{'est. jobs':>10}{'tasks':>7}{'mem':>8}{'walltime':>10}")
    for st in plan:
        c = st.category
        click.echo(f"{c:<20}{est.get(c, '?'):>10}{sizes[c]:>7}"
                   f"{mem_p.get(c, mem_d):>8}{wt_p.get(c, wt_d):>10}")
    for w in warns:
        click.echo(f"⚠ {w}", err=True)
    files = write_pbs_chain(
        plan, output_dir, os.getcwd(), [exe], max_tasks=max_tasks,
        tasks=task_n, mem=mem_d, mem_per=mem_p, walltime=wt_d, walltime_per=wt_p,
        queue=queue, account=account, extra=directive, setup=setup,
        next_ncpus=next_ncpus, new_jobs_first=not no_new_jobs)
    click.echo(f"✓ {len(plan)} steps → {len(files)} files in {output_dir}/:")
    for f in files:
        click.echo(f"  {f}")
    if tech != 1:
        click.echo(f"Database: allow at least {n_max + 20} connections "
                   f"(max_connections).")
    click.echo(f"Submit on the login node: bash {output_dir}/submit.sh")


@utils_hpc.command(name="status")
@click.option("-o", "--output-dir", default="hpc", show_default=True)
def utils_hpc_status(output_dir):
    """Jobs per step (To do / In progress / Done / Failed) and PBS state of the chain."""
    import subprocess
    from ..core.workflow import get_workflow_job_counts
    counts = get_workflow_job_counts(project_db(), by_step=True)
    click.echo(f"{'step':<24}{'Todo':>8}{'InProg':>8}{'Done':>8}{'Failed':>8}")
    for name, c in counts.items():
        click.echo(f"{name:<24}{c.get('T', 0):>8}{c.get('I', 0):>8}"
                   f"{c.get('D', 0):>8}{c.get('F', 0):>8}")
    jf = os.path.join(output_dir, "jobs.txt")
    if not os.path.isfile(jf):
        click.echo(f"(no {jf}: chain not submitted from here)")
        return
    ids = [ln.split()[0] for ln in open(jf) if ln.strip()]
    try:
        out = subprocess.run(["qstat", "-x", "-t"] + ids, capture_output=True,
                             text=True, timeout=60)
        click.echo(out.stdout or out.stderr)
    except (OSError, subprocess.SubprocessError) as e:
        click.echo(f"qstat not available here ({e}); job ids in {jf}.")


@utils_hpc.command(name="report")
@click.option("-o", "--output-dir", default="hpc", show_default=True)
def utils_hpc_report(output_dir):
    """Per step: tasks, jobs, time per job, peak memory, killed tasks; next --mem/--walltime.

    Reads hpc/logs (each worker logs its jobs, time and peak memory at the
    end). A task without that line was killed (walltime, memory) or crashed.
    """
    import statistics
    from ..core.hpc import parse_logs, suggest
    logdir = os.path.join(output_dir, "logs")
    if not os.path.isdir(logdir):
        raise click.ClickException(f"No {logdir}: run the chain first.")
    rep = parse_logs(logdir)
    click.echo(f"{'step':<20}{'tasks':>6}{'ended':>6}{'jobs':>7}{'failed':>7}"
               f"{'s/job med':>10}{'s/job max':>10}{'task max s':>11}{'peak MB':>8}")
    hints = []
    for (nn, cat), d in sorted(rep.items()):
        pj = d["per_job"]
        med = f"{statistics.median(pj):.1f}" if pj else "-"
        mx = f"{max(pj):.1f}" if pj else "-"
        tmax = f"{max(d['seconds']):.0f}" if d["seconds"] else "-"
        pk = f"{max(d['peak_mb'])}" if d["peak_mb"] else "-"
        click.echo(f"{cat:<20}{d['tasks']:>6}{d['ended']:>6}{d['jobs']:>7}"
                   f"{d['failed']:>7}{med:>10}{mx:>10}{tmax:>11}{pk:>8}")
        m, w = suggest(d)
        if m:
            hints.append(f"--mem {cat}={m}")
        if w:
            hints.append(f"--walltime {cat}={w}")
        if d["ended"] < d["tasks"]:
            click.echo(f"  ⚠ {d['tasks'] - d['ended']} task(s) of {cat} did not "
                       f"finish (killed or crashed): see {logdir}/{nn}_{cat}_*.log")
    limits = next((d["limits"] for d in rep.values() if d["limits"]), [])
    for ln in limits[:10]:
        click.echo(f"  ⚠ PBS: {ln}")
    if hints:
        click.echo("\nNext run (1.5 × the largest peak / longest task):\n  "
                   + " ".join(hints))


@utils.command(name="run-workflow")
@click.option("-t", "--threads", default=None, type=int,
              help="Number of parallel workers per step (default: the "
                   "top-level 'msnoise -t N', else 1).")
@click.option("--hpc/--no-hpc", default=True, show_default=True,
              help="HPC mode: the workers do not create the next step's "
                   "jobs; 'new-jobs --after' runs once between steps (faster). "
                   "--no-hpc: each worker batch creates them (global.hpc is "
                   "ignored here).")
@click.option("--from", "from_category", default=None, metavar="CATEGORY",
              help="Run this category and the steps that come after it in "
                   "the workflow graph.")
@click.option("--until", "until_category", default=None, metavar="CATEGORY",
              help="Run this category and the steps it needs (e.g. --until "
                   "psd_rms runs psd and psd_rms only).")
@click.option("--on-failure", "on_failure",
              type=click.Choice(["stop", "continue"]), default="stop",
              show_default=True,
              help="What to do when a step exits non-zero.")
@click.option("--chunk-size", "chunk_size", default=0, show_default=True,
              help="--chunk-size passed to 'cc preprocess' and 'stats compute-psd' "
                   "(stations per batch) and 'cc compute-cc' (pairs per batch).")
@click.option("--dry-run", is_flag=True,
              help="Print the execution plan without running anything.")
@click.option("--export-script", "export_script", default=None,
              metavar="PATH",
              help="Write a shell script to PATH instead of executing.")
@click.option("--no-check", "no_check", is_flag=True,
              help="Skip the project checks (msnoise config check) run first.")
@click.pass_context
def utils_run_workflow(ctx, threads, hpc, from_category, until_category,
                       on_failure, chunk_size, dry_run, export_script, no_check):
    """Run all workflow steps in topological order.

    Discovers active steps from the database, sorts them by dependency order,
    and executes the appropriate ``msnoise`` sub-command for each category.
    Stops (or continues, see --on-failure) if any step fails.

    Examples:

    \b
      msnoise utils run-workflow                    # run everything, 1 worker
      msnoise utils run-workflow -t 8               # 8 parallel workers
      msnoise utils run-workflow --from stack        # resume from stack
      msnoise utils run-workflow --until mwcs_dtt    # stop after mwcs_dtt
      msnoise utils run-workflow --dry-run           # preview plan
      msnoise utils run-workflow --export-script run.sh  # write shell script
    """
    if threads is None:
        threads = (ctx.obj or {}).get("MSNOISE_threads", 1) or 1
    import subprocess
    import datetime as _dt
    from ..core.workflow import run_workflow_plan, is_terminal_category

    session = project_db()

    if not no_check:
        from ..core.checks import check_project
        try:
            _issues = check_project(session, disk=True)
        except Exception as e:  # noqa: BLE001 (logged) - never block the run on a checker bug
            click.echo(f"⚠ project checks could not run: {e}", err=True)
            _issues = []
        _err = [i for i in _issues if i.level == "error"]
        _warn = [i for i in _issues if i.level == "warning"]
        if _err or _warn:
            _print_issues(_err + _warn)
        if _err:
            click.echo(f"\n{len(_err)} error(s): fix them, or run with "
                       f"--no-check.", err=True)
            ctx.exit(1)
            return

    # Steps run one after the other: creating the next step's jobs once per
    # step (HPC) is always faster. The workers read the mode from the
    # environment (msnoise.params), whatever global.hpc says.
    hpc_mode = hpc
    _hpc_env = "Y" if hpc_mode else "N"

    try:
        plan = run_workflow_plan(
            session,
            threads=threads,
            hpc=hpc_mode,
            from_category=from_category,
            until_category=until_category,
            chunk_size=chunk_size,
        )
    except ValueError as e:
        raise click.BadParameter(str(e))

    if not plan:
        raise click.ClickException(
            "No runnable steps found in the active workflow. Start a project "
            "with 'msnoise db init -y' or '--from-yaml', or add steps with "
            "'msnoise config create-set'.")

    def _flag_count(category, flag):
        """Number of jobs with *flag* in the steps of *category*."""
        from ..msnoise_table_def import Job, WorkflowStep
        from sqlalchemy import func
        db_ = connect()
        try:
            return (db_.query(func.count(Job.ref))
                    .join(WorkflowStep, Job.step_id == WorkflowStep.step_id)
                    .filter(WorkflowStep.category == category,
                            Job.flag == flag).scalar() or 0)
        finally:
            db_.close()

    def _done_since(category, since):
        """Number of jobs of *category* marked Done after *since*."""
        from ..msnoise_table_def import Job, WorkflowStep
        from sqlalchemy import func
        db_ = connect()
        try:
            return (db_.query(func.count(Job.ref))
                    .join(WorkflowStep, Job.step_id == WorkflowStep.step_id)
                    .filter(WorkflowStep.category == category, Job.flag == "D",
                            Job.lastmod >= since).scalar() or 0)
        finally:
            db_.close()

    def _next_jobs_missing(category):
        """True when *category* has Done jobs but its next steps have none.

        Next steps through filter steps (no jobs); e.g. preprocess jobs marked
        Done outside run-workflow.
        """
        from ..msnoise_table_def import Job, WorkflowStep, WorkflowLink
        db_ = connect()
        try:
            steps = {s.step_id: s.category for s in db_.query(WorkflowStep)}
            links = db_.query(WorkflowLink.from_step_id, WorkflowLink.to_step_id).all()
            frontier = {i for i, c in steps.items() if c == category}
            nxt = set()
            while frontier:
                kids = {t for f, t in links if f in frontier}
                nxt |= {k for k in kids if steps.get(k) != "filter"}
                frontier = {k for k in kids if steps.get(k) == "filter"}
            if not nxt or not _flag_count(category, "D"):
                return False
            return not db_.query(Job.ref).filter(Job.step_id.in_(nxt)).first()
        finally:
            db_.close()

    def _failed_jobs(category):
        """Number of Failed jobs of the steps of *category*."""
        return _flag_count(category, "F")

    # Build the command list for each step
    # Each entry: (display_label, [full argv list], hpc_after bool)
    import shutil
    _msnoise_bin = shutil.which("msnoise")
    if _msnoise_bin is None:
        import pathlib
        _msnoise_bin = str(pathlib.Path(sys.executable).parent / "msnoise")
    msnoise_exe = [_msnoise_bin]

    def _step_argv(step, n_threads=None):
        """Full argv for a RunStep.  -t N and verbosity flags are top-level msnoise options."""
        base = msnoise_exe[:]
        n_threads = threads if n_threads is None else n_threads
        if n_threads != 1:
            base += ["-t", str(n_threads)]
        verbosity = ctx.obj.get("MSNOISE_verbosity", "INFO")
        if verbosity == "DEBUG":
            base += ["-v"]
        elif verbosity == "WARNING":
            base += ["-q"]
        return base + step.cmd_tokens

    def _hpc_argv(category):
        return msnoise_exe + ["new-jobs", "--after", category]

    def _propagate(category):
        """``new-jobs --after category`` in this process (no Python start-up per step).

        0 if it worked.
        """
        from ..s02_new_jobs import main as _new_jobs
        try:
            _new_jobs(False, False, category)
            return 0
        except Exception:  # noqa: BLE001 - logged; the caller reports it
            logger.exception(f"new-jobs --after {category} failed")
            return 1

    # Dry-run / export-script mode
    def _fmt_cmd(argv):
        """Human-readable command: replace the full msnoise path with 'msnoise'."""
        tokens = argv[1:]   # strip the msnoise binary path
        return "msnoise " + " ".join(tokens)

    if dry_run or export_script:
        rows = []   # (label, command)
        for i, step in enumerate(plan, 1):
            hint = f"  # {step.job_count} T jobs" if step.job_count else ""
            rows.append((f"[{i:02d}/{len(plan):02d}] {step.category}",
                         _fmt_cmd(_step_argv(step)) + hint))
            if step.hpc_after:
                rows.append((f"    [HPC] new-jobs --after {step.category}",
                             _fmt_cmd(_hpc_argv(step.category)) + "  # HPC propagation"))
        if not export_script:
            for label, cmd in rows:
                click.echo(f"{label:<30} {cmd}")
            return
        lines = [x for label, cmd in rows for x in (f"echo '{label}'", cmd)]
        ts = _dt.datetime.now().strftime("%Y-%m-%dT%H:%M:%SZ")
        head = ["#!/bin/bash", f"# MSNoise workflow script — generated {ts}",
                f"# Project: {os.getcwd()}",
                f"# Steps: {' '.join(s_.category for s_ in plan)}",
                "set -e" if on_failure == "stop" else "# set -e  (--on-failure=continue)",
                f"export MSNOISE_HPC={_hpc_env}  # workers follow the plan", ""]
        with open(export_script, "w") as fh:
            fh.write("\n".join(head + lines) + "\n")
        os.chmod(export_script, 0o755)
        click.echo(f"✓ Script written to: {export_script}")
        return

    if not hpc_mode and not any(step.job_count for step in plan):
        # workers only create jobs from the batches they process: with no
        # job To do anywhere, every step would start and stop
        click.echo("Nothing to do: no job is To do. New data: msnoise "
                   "scan_archive && msnoise new-jobs; after a parameter change: "
                   "msnoise reset <step> -a -d; failed or stuck jobs: msnoise "
                   "reset <step>.")
        return

    # Execute
    from ..core.workflow import get_workflow_chains
    _entry = {c for c, m in get_workflow_chains().items()
              if m.get("is_entry_point")} | {"psd", "amplitude"}
    results = []   # (category, status, elapsed, detail)
    t_total_start = time.time()
    # jobs marked Done from now on need their next jobs (HPC propagation)
    _run_start = (_dt.datetime.now(_dt.timezone.utc)
                  - _dt.timedelta(seconds=1))
    failed_cats = []

    from ..core import progress as _progress
    _bars = _progress.wanted(ctx.obj)
    if _bars:
        # bars on screen; the lines of every step go to logs/run_workflow_*.log
        _logfile = _progress.log_path("run_workflow")
        _logfh = open(_logfile, "a", buffering=1, encoding="utf-8")
        _tail = _progress.LogTail(_logfile)
        _db = project_db()
        _base = _progress.snapshot(_db)
        _view = _progress.ProgressView(
            list(dict.fromkeys(s_.category for s_ in plan)), baseline=_base)
        _view.__enter__()
        # in-process steps (new-jobs --after) log to the file, not over the bars
        from ..core import log as _log
        _log.setup(ctx.obj.get("MSNOISE_verbosity", "INFO"), stream=_logfh)

        def _say(msg, err=False):
            _logfh.write(msg + "\n")
            if err:
                _view.console.print(msg.strip(), style="red", markup=False,
                                    highlight=False)

        def _run(argv_, category=None):
            env = dict(os.environ, MSNOISE_PROGRESS="0", MSNOISE_HPC=_hpc_env)
            if category:
                _view.begin(category)
            p_ = subprocess.Popen(argv_, cwd=os.getcwd(), stdout=_logfh,
                                  stderr=subprocess.STDOUT, env=env)
            while p_.poll() is None:
                _progress._refresh(_view, _tail)
                with contextlib.suppress(subprocess.TimeoutExpired):
                    p_.wait(timeout=1.0)   # returns as soon as it ends
            return p_
    else:
        def _say(msg, err=False):
            click.echo(msg, err=err)

        def _run(argv_, category=None):
            return subprocess.run(argv_, cwd=os.getcwd(),
                                  env=dict(os.environ, MSNOISE_HPC=_hpc_env))

    for i, step in enumerate(plan, 1):
        n = len(plan)
        jobs_hint = (f" ({step.job_count} jobs to do)" if step.job_count
                     else " (nothing to do)" if i == 1 or step.category in _entry
                     else " (jobs come from the previous steps)")
        _say(f"\n[{i:02d}/{n:02d}] {step.category}{jobs_hint}")

        # the previous steps are finished: this is the real number of jobs
        todo = _flag_count(step.category, "T")
        if todo == 0:
            # no worker to start (32 workers starting and finding nothing
            # takes a while)
            _say("      ✓ nothing to do")
            if _bars:
                _view.begin(step.category)
                _view.finish(step.category, ok=True)
                _progress._refresh(_view, _tail)
            results.append((step.category, "ok", 0.0, None))
        if todo:
            # never more workers than jobs
            argv = _step_argv(step, min(threads, todo) if threads > 1 else threads)
            _say(f"      → {_fmt_cmd(argv)}")
            failed_before = _failed_jobs(step.category)
            t0 = time.time()
            result = _run(argv, step.category)
            elapsed = time.time() - t0
            if _bars:
                _view.finish(step.category, ok=result.returncode == 0)
                _progress._refresh(_view, _tail)
                _progress._flush_hidden(_view, _tail)
            new_failed = _failed_jobs(step.category) - failed_before

            if result.returncode == 0 and new_failed > 0:
                # some jobs failed (e.g. a pair without REF), the step itself
                # ran: keep going for the other pairs, report at the end
                detail = f"{new_failed} job(s) Failed"
                _say(f"      ⚠ done in {elapsed:.1f}s — {detail} "
                           f"(inspect with 'msnoise info -j', retry with "
                           f"'msnoise reset {step.category}')", err=True)
                results.append((step.category, "fail", elapsed, detail))
                failed_cats.append(step.category)
            elif result.returncode == 0:
                _say(f"      ✓ done in {elapsed:.1f}s")
                results.append((step.category, "ok", elapsed, None))
            else:
                detail = f"exit {result.returncode}"
                _say(f"      ✗ FAILED ({detail}) in {elapsed:.1f}s", err=True)
                _stuck = _flag_count(step.category, "I")
                if _stuck:
                    _say(f"      {_stuck} job(s) left In progress: after fixing the "
                               f"cause, 'msnoise reset {step.category}' puts them (and "
                               f"the Failed ones) back to To do.", err=True)
                results.append((step.category, "fail", elapsed, detail))
                failed_cats.append(step.category)
                if not step.hpc_after and not is_terminal_category(step.category):
                    # batches marked Done before the crash may not have created
                    # their downstream jobs: create them now (a rerun needs them)
                    _argv = _hpc_argv(step.category)
                    _say(f"      → {_fmt_cmd(_argv)}  [downstream jobs of the batches done]")
                    if _propagate(step.category) != 0:
                        failed_cats.append(f"new-jobs --after {step.category}")
                if on_failure == "stop":
                    _say("      Stopping (--on-failure=stop).", err=True)
                    break

        # HPC propagation step: only when this run marked jobs Done (going
        # through all the Done jobs of a big project takes seconds per step)
        if (step.hpc_after and (not todo or result.returncode == 0
                                or on_failure == "continue")
                and (_done_since(step.category, _run_start)
                     or _next_jobs_missing(step.category))):
            hpc_argv = _hpc_argv(step.category)
            _say(f"      → {_fmt_cmd(hpc_argv)}  [HPC propagation]")
            if _propagate(step.category) != 0:
                _say(f"      ✗ new-jobs --after {step.category} failed", err=True)
                failed_cats.append(f"new-jobs --after {step.category}")

    if _bars:
        _progress._refresh(_view, _tail)
        _view.__exit__(None, None, None)
        _logfh.close()
        click.echo(f"log: {_logfile}")

    # Summary
    total_elapsed = time.time() - t_total_start
    n_ok   = sum(1 for _, s, _, _ in results if s == "ok")
    n_fail = sum(1 for _, s, _, _ in results if s == "fail")
    n_skip = len(plan) - len(results)

    click.echo(f"\n{'═' * 54}")
    click.echo(f" Run complete in {total_elapsed:.1f}s: "
               f"{n_ok} ✓  {n_fail} ✗  {n_skip} skipped")
    if failed_cats:
        click.echo(f" Failed: {', '.join(failed_cats)}", err=True)
        ctx.exit(1)


@utils.command(name="watch")
@click.option("--interval", default=2.0, show_default=True,
              help="Seconds between two counts of the jobs.")
@click.option("--step", "steps", multiple=True, metavar="CATEGORY",
              help="Show only these steps (repeat the option); default: all "
                   "steps that have jobs.")
def utils_watch(interval, steps):
    """Show the progress of the running steps until no job is left to do.

    Reads the job table: works for any workers, started by run_workflow,
    by hand, or on other machines sharing the database. Ctrl-C to stop
    watching (the workers go on).
    """
    from ..core.progress import follow
    with contextlib.suppress(KeyboardInterrupt):
        follow(connect, categories=list(steps) or None, interval=interval)


@utils.command(name="download")
@click.option("--sds-path", "sds_path", default=None,
              type=click.Path(file_okay=False, writable=True),
              metavar="PATH",
              help="SDS archive root to write into.  Auto-detected from the "
                   "DataSource table when unambiguous; falls back to ./SDS.")
@click.option("--startdate", default=None, metavar="YYYY-MM-DD",
              help="Override project startdate.")
@click.option("--enddate", default=None, metavar="YYYY-MM-DD",
              help="Override project enddate.")
@click.option("-c", "--connections", default=3, show_default=True, type=click.IntRange(1, 20),
              help="Parallel connections per data source. More can help when the "
                   "data center limits each connection; mind its usage policy.")
@click.pass_context
def utils_download(ctx, sds_path, startdate, enddate, connections):
    """Download waveforms from FDSN/EIDA sources into an SDS archive.

    Reads remote DataSource entries and the station table from the database,
    builds an ObsPy Inventory for server-side station gating, and runs
    ObsPy MassDownloader for the project date range.  Waveforms are written
    as day-aligned MiniSEED files in SDS layout.

    The SDS write root is resolved in order:
    --sds-path → single unambiguous local SDS DataSource → ./SDS (warning).

    StationXML is stored alongside and never overwritten.  Traces are never
    discarded for missing instrument response.

    Example::

        msnoise utils download
        msnoise utils download --sds-path /data/SDS
        msnoise utils download --startdate 2013-06-01 --enddate 2013-06-30
        msnoise utils download -c 6        # 6 parallel connections per source

    The rate is mostly set by the data volume (a 100 Hz channel is 5–15 MB
    per day) and by the data center: the log gives it
    ("Downloaded ... MB [... KB/sec]").
    """
    from ..msnoise_table_def import declare_tables
    from ..core.fdsn import is_remote_source, mass_download
    from ..core.stations import add_data_source
    from pathlib import Path

    db      = project_db()
    _schema = declare_tables()
    sds_root = mass_download(db, _schema,
                             sds_root=Path(sds_path) if sds_path else None,
                             startdate_override=startdate,
                             enddate_override=enddate,
                             connections=connections).resolve()
    # the next steps read the stations' data source: point them to the archive
    # (later downloads still use every remote source, whatever the station's)
    local = [ds for ds in db.query(_schema.DataSource)
             if ds.uri and not is_remote_source(ds.uri)
             and Path(ds.uri).expanduser().resolve() == sds_root]
    remote_ids = {ds.ref for ds in db.query(_schema.DataSource)
                  if is_remote_source(ds.uri)}
    moved = [s for s in db.query(_schema.Station)
             if s.used and (s.data_source_id or 1) in remote_ids]
    if moved:
        if local:
            ds = local[0]
        else:
            names = {d.name for d in db.query(_schema.DataSource)}
            name = next(n for n in ("local", *(f"local{i}" for i in range(2, 99)))
                        if n not in names)
            ds = add_data_source(db, name, uri=str(sds_root))
            click.echo(f"Data source {ds.name!r} added: {sds_root}")
        for s in moved:
            s.data_source_id = ds.ref
        db.commit()
        click.echo(f"{len(moved)} station(s) now read from {ds.name!r}. "
                   f"Next: msnoise scan-archive --init")


# msnoise project  — project archive commands (no DB required)

@cli.group(cls=OrderedGroup)
def project():
    """Commands for exporting and importing MSNoise project archives."""


@project.command(name="export")
@click.option(
    "--level",
    "levels",
    multiple=True,
    metavar="LEVEL",
    help="Level(s) to export.  Repeat for multiple (e.g. --level stack --level dvv).  "
         "Pass 'all' to export every level that has content on disk.",
)
@click.option(
    "--output", "-o",
    default=None,
    metavar="PATH",
    help="Destination .tar.zst file (single level only).",
)
@click.option(
    "--output-dir",
    default=None,
    metavar="DIR",
    help="Destination directory for multi-level export.  One .tar.zst per level "
         "plus bundle_pointer.yaml are written here.",
)
@click.option(
    "--url-base",
    default="",
    metavar="URL",
    help="URL prefix for bundle_pointer.yaml (e.g. https://ftp.example.org/msnoise/study).  "
         "Placeholder strings are written when omitted.",
)
@click.option(
    "--project-dir",
    default=".",
    show_default=True,
    metavar="DIR",
    help="MSNoise project root (default: current directory).",
)
def project_export(levels, output, output_dir, url_base, project_dir):
    """Export project archive(s) at one or more entry levels.

    Single level — writes one .tar.zst and prints its SHA-256::

        msnoise project export --level stack -o /data/level_stack.tar.zst

    Multiple levels — writes one archive per level plus bundle_pointer.yaml::

        msnoise project export --level stack --level dvv \\
            --output-dir /data/bundles/

    All levels with content on disk::

        msnoise project export --level all --output-dir /data/bundles/ \\
            --url-base https://ftp.seismology.be/msnoise/study
    """
    from ..core.project_io import export_project, export_project_levels

    if not levels:
        raise click.UsageError("Provide at least one --level (or --level all).")

    # Single-level shorthand: --level X -o file.tar.zst
    if list(levels) != ["all"] and len(levels) == 1 and output and not output_dir:
        level = levels[0]
        click.echo(f"Exporting level={level!r} from {project_dir!r} → {output!r}")
        sha = export_project(project_dir, level, output)
        click.echo(f"Done.  SHA-256: {sha}")
        click.echo(f"Paste into bundle_pointer.yaml:\n  sha256: \"{sha}\"")
        return

    # Multi-level path — requires --output-dir
    if not output_dir:
        raise click.UsageError(
            "Multi-level export requires --output-dir.  "
            "Use -o FILE only for a single --level."
        )

    level_arg = "all" if list(levels) == ["all"] else list(levels)
    click.echo(f"Exporting level(s)={level_arg!r} → {output_dir!r}")
    exported = export_project_levels(project_dir, level_arg, output_dir, url_base=url_base)
    if not exported:
        click.echo("No levels had content to export.")
    else:
        click.echo(f"\nExported {len(exported)} archive(s): {list(exported)}")
        click.echo("Review and update the URLs in bundle_pointer.yaml before publishing.")


@project.command(name="import")
@click.option(
    "--from", "pointer",
    required=True,
    metavar="PATH",
    help="Path to bundle_pointer.yaml.",
)
@click.option(
    "--level",
    "levels",
    multiple=True,
    metavar="LEVEL",
    help="Entry level(s) to download and import.  Repeat for multiple levels "
         "(e.g. --level stack --level dvv).  Pass 'all' to download every "
         "level listed in bundle_pointer.yaml.",
)
@click.option(
    "--project-dir",
    default=".",
    show_default=True,
    metavar="DIR",
    help="Destination directory (created if absent).",
)
@click.option(
    "--with-jobs",
    is_flag=True,
    default=False,
    help="Reconstruct flag=D jobs from the extracted _output/ tree "
         "so the pipeline can be resumed immediately.",
)
def project_import(pointer, levels, project_dir, with_jobs):
    """Download and import project archive(s) from a bundle_pointer.yaml.

    Downloads .tar.zst archive(s) for the requested level(s), verifies
    SHA-256, extracts all into the same project directory, initialises
    the database, and optionally reconstructs flag=D jobs.

    Examples::

        # single level
        msnoise project import --from bundle_pointer.yaml --level stack

        # multiple levels — all extracted into the same project dir
        msnoise project import --from bundle_pointer.yaml \\
            --level stack --level dvv --project-dir ./my_project --with-jobs

        # everything in bundle_pointer.yaml
        msnoise project import --from bundle_pointer.yaml \\
            --level all --project-dir ./my_project --with-jobs
    """
    from ..core.project_io import import_project_archive
    from ..project import MSNoiseProject

    if not levels:
        raise click.UsageError("Provide at least one --level (or --level all).")

    # "all" as a single value means download everything
    level_arg = "all" if list(levels) == ["all"] else list(levels)

    root = import_project_archive(pointer, level_arg, project_dir)
    click.echo(f"Extracted to {root}")

    proj = MSNoiseProject.from_project_dir(root)
    proj.init_db(with_jobs=with_jobs)
    click.echo("Database initialised.")

    if with_jobs:
        from ..core.project_io import LEVEL_NEXT, imported_levels
        nxt = [LEVEL_NEXT[lv] for lv in imported_levels(root) if LEVEL_NEXT[lv]]
        if nxt:
            click.echo("\nReady.  Resume the pipeline with:\n"
                       + "\n".join(f"  msnoise new-jobs --after {c}"
                                    for c in nxt))


def run():
    """Console entry point: run the CLI, log MSNoiseError without a traceback."""
    # a pipe on Windows uses the locale code page (cp1252): replace the
    # characters it cannot encode (✓, ✗, —) instead of crashing
    for stream in (sys.stdout, sys.stderr):
        with contextlib.suppress(AttributeError, ValueError):
            stream.reconfigure(errors="replace")
    try:
        cli(obj={})
    except MSNoiseError as e:
        logging.critical(str(e))
        sys.exit(1)
