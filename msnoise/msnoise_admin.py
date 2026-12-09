"""
MSNoise Web Administration Interface - Consolidated Version

This module provides a Flask-Admin based web interface for managing MSNoise
configurations, workflow chains, filters, and data processing jobs.

Key Features:
- Unified Configuration Management (global and workflow-specific)
- Dynamic Workflow Chain Creation and Management
- Enhanced Filter Management with Workflow Associations
- Simplified Base Classes with Modern Flask-Admin
- Generic Workflow Handling driven by Database Schema
"""

import os

from flask import Flask, request, flash, render_template_string
from flask_admin import Admin
from flask_admin.contrib.sqla import ModelView
from flask_admin.actions import action
from flask_babel import Babel, gettext, ngettext
from markupsafe import Markup
from flask_wtf import FlaskForm
from flask_wtf.csrf import CSRFProtect
from sqlalchemy import func
from wtforms import SelectField

from .core.db import connect, get_logger
from .msnoise_table_def import declare_tables
from .core.workflow import get_workflow_chains as _get_workflow_chains


# Initialize Flask app and extensions
app = Flask(__name__)
# Random per-process key unless MSNOISE_ADMIN_SECRET_KEY is set: sessions and
# CSRF tokens then simply expire when the admin restarts.
app.config['SECRET_KEY'] = (os.environ.get('MSNOISE_ADMIN_SECRET_KEY')
                            or os.environ.get('SECRET_KEY')
                            or os.urandom(32).hex())
# Every POST (model views, custom views, actions) must carry a CSRF token.
csrf = CSRFProtect(app)


def get_app():
    """Return the Flask application instance for testing.
    Ensures admin routes are registered before the app is returned.
    """
    global _ADMIN
    if _ADMIN is None:
        _ADMIN = create_admin_app()
        from .web import register
        register(app)
    return app


_ADMIN = None

# Babel for internationalization
babel = Babel(app)

# Database connection
db_session = connect()

# Get schema from declare_tables
schema = declare_tables()

# Logger
logger = get_logger('msnoise.admin', loglevel="INFO")




# ============================================================================
# Base Classes and Utilities
# ============================================================================

class BaseModelView(ModelView):
    """
    Enhanced base model view with common functionality for all MSNoise models.
    Simplified from the original complex implementation.
    """

    # Forms carry a Flask-WTF CSRF token (checked by CSRFProtect)
    form_base_class = FlaskForm

    # Common settings
    can_export = True
    can_view_details = True
    page_size = 50
    can_set_page_size = True

    # Default column formatters
    column_formatters = {
        'used': lambda view, context, model, name: Markup('✓' if model.used else '✗') if hasattr(model, 'used') else '',
    }

    def __init__(self, model, session, *args, **kwargs):
        super(BaseModelView, self).__init__(model, session, *args, **kwargs)
        self.session = session


def _code(value):
    """``<code>value</code>`` with *value* HTML-escaped."""
    return Markup('<code>{}</code>').format(value) if value else ''


def _badge(value, kind="info"):
    """Bootstrap 4 badge with the text HTML-escaped."""
    return Markup('<span class="badge badge-{}">{}</span>').format(kind, value)




# ============================================================================
# 1. Single ConfigView - Unified Configuration Management
# ============================================================================

class ConfigView(BaseModelView):
    """
    Unified configuration management for both global and workflow-specific settings.
    This replaces all the separate DvvMwcsView, DvvStretchingView, etc. classes.
    """

    column_list = ['category', 'name', 'set_number', 'value', 'description']
    column_searchable_list = ['name', 'category', 'value', 'description']
    column_filters = ['category', 'set_number']
    column_sortable_list = ['name', 'category', 'set_number']

    # Parameters come from the config_*.csv definitions: only the value is
    # editable here; rows are created with config sets.
    can_create = False
    form_columns = ['value']

    column_descriptions = {
        'name': 'Parameter name (e.g., maxlag, dtt_minlag)',
        'category': 'Configuration category (global, mwcs, stretching, etc.)',
        'set_number': 'Configuration set number',
        'value': 'Current parameter value (validated on save)',
        'description': 'Description of what this parameter does',
    }

    column_formatters = dict(BaseModelView.column_formatters, **{
        'value': lambda view, context, model, name: _code(model.value),
        'category': lambda view, context, model, name: _badge(model.category),
        'param_type': lambda view, context, model, name: _badge(model.param_type, 'secondary'),
        'set_number': lambda view, context, model, name: str(model.set_number) if model.set_number is not None else 'Global',
    })

    def __init__(self, session, *args, **kwargs):
        super(ConfigView, self).__init__(schema.Config, session, *args, **kwargs)

    def update_model(self, form, model):
        """Validate the new value with the shared core setter."""
        from .core.config import set_config_value
        try:
            set_config_value(self.session, model.category, model.set_number,
                             model.name, form.value.data)
            return True
        except Exception as e:
            self.session.rollback()
            flash(f'Failed to update {model.name}: {e}', 'error')
            return False


# ============================================================================
# 4. Simplified Base Classes - Standard Model Views
# ============================================================================



def _int_or_none(v):
    return int(v) if v not in (None, '', 'None') else None


class StationView(BaseModelView):
    """Simplified station management"""

    column_list = ['ref', 'net', 'sta', 'X', 'Y', 'altitude', 'coordinates',
                   'used', 'data_source_id']
    column_searchable_list = ['net', 'sta']
    column_filters = ['net', 'coordinates', 'used', 'data_source_id']
    column_sortable_list = ['ref', 'net', 'sta', 'X', 'Y', 'used', 'data_source_id']
    column_labels = {'data_source_id': 'DataSource'}
    column_descriptions = {'data_source_id': 'NULL = project default (DataSource id=1)'}

    form_columns = ['net', 'sta', 'X', 'Y', 'altitude', 'coordinates',
                    'used_location_codes', 'used_channel_names', 'used',
                    'data_source_id']

    form_overrides = {'data_source_id': SelectField}
    form_args = {'data_source_id': {'label': 'DataSource', 'coerce': _int_or_none}}

    def __init__(self, session, *args, **kwargs):
        super(StationView, self).__init__(schema.Station, session, *args, **kwargs)

    def _prepare(self, form):
        form.data_source_id.choices = [('', 'Project default (id=1)')] + [
            (ds.ref, f"{ds.ref}: {ds.name}") for ds in
            self.session.query(schema.DataSource).order_by(schema.DataSource.ref)]
        return form

    def create_form(self, obj=None):
        return self._prepare(super().create_form(obj))

    def edit_form(self, obj=None):
        return self._prepare(super().edit_form(obj))


class JobView(BaseModelView):
    """Enhanced Job view with workflow support"""

    def __init__(self, session, *args, **kwargs):
        # Import Job model here to avoid circular imports
        from .msnoise_table_def import Job
        # Call parent with model and session
        super(JobView, self).__init__(Job, session, *args, **kwargs)

    column_list = ['ref', 'day', 'pair', 'step_name', 'lineage', 'priority', 'flag', 'lastmod']
    # plain columns only: relationship formatters hit a closed session while
    # the CSV is streamed (DetachedInstanceError)
    column_export_list = ['ref', 'day', 'pair', 'jobtype', 'lineage_id',
                          'priority', 'flag', 'lastmod']
    column_formatters_export = {'priority': lambda v, c, m, p: m.priority,
                                'flag': lambda v, c, m, p: m.flag}
    column_searchable_list = ['day', 'pair', 'jobtype']
    column_filters = ['flag', 'jobtype', 'day', 'priority']
    column_default_sort = [('priority', True), ('lastmod', False)]

    column_labels = {
        'ref': 'Job ID',
        'day': 'Date',
        'pair': 'Station Pair',
        'step_name': 'Step',
        'lineage': 'Lineage',
        'priority': 'Priority',
        'flag': 'Status',
        'lastmod': 'Last Modified'
    }
    column_descriptions = {
        'step_name': 'Workflow step name',
        'lineage': 'Upstream steps this job belongs to',
        'priority': 'Job priority (higher = more important)',
        'flag': 'T=Todo, I=In Progress, D=Done, F=Failed',
    }

    _FLAG_BADGES = {'T': ('warning', 'Todo'), 'I': ('info', 'In Progress'),
                    'D': ('success', 'Done'), 'F': ('danger', 'Failed')}

    column_formatters = {
        'flag': lambda v, c, m, p: _badge(*reversed(JobView._FLAG_BADGES.get(
            m.flag, ('secondary', m.flag)))),
        'priority': lambda v, c, m, p: _badge(
            m.priority, "danger" if m.priority > 5 else "warning" if m.priority > 0 else "secondary"),
        'step_name': lambda v, c, m, p: (m.workflow_step.step_name
                                         if getattr(m, 'workflow_step', None) else 'N/A'),
        'lineage': lambda v, c, m, p: m.lineage or '',
    }

    # Jobs are created by the workflow (new_jobs / propagation), not by hand;
    # only the status and priority can be edited.
    can_create = False
    form_columns = ['flag', 'priority']
    form_choices = {'flag': [('T', 'Todo'), ('I', 'In Progress'),
                             ('D', 'Done'), ('F', 'Failed')]}

    def get_query(self):
        from .msnoise_table_def import WorkflowStep
        return self.session.query(self.model).outerjoin(WorkflowStep)

    def get_count_query(self):
        from .msnoise_table_def import WorkflowStep
        return self.session.query(func.count('*')).select_from(self.model).outerjoin(WorkflowStep)

    def _set_flags(self, ids, flag, label):
        from .core.workflow import set_job_flags
        try:
            count = set_job_flags(self.session, ids, flag)
            flash(ngettext(f'Job marked {label}.',
                           f'%(count)s jobs marked {label}.',
                           count, count=count), 'success')
        except Exception as ex:
            self.session.rollback()
            if not self.handle_view_exception(ex):
                raise
            flash(gettext('Failed to update jobs. %(error)s', error=str(ex)), 'error')

    @action('reset_jobs', 'Reset to Todo', 'Reset the selected jobs to Todo?')
    def action_reset_jobs(self, ids):
        self._set_flags(ids, 'T', 'Todo')

    @action('mark_done', 'Mark as Done', 'Mark the selected jobs as Done?')
    def action_mark_done(self, ids):
        self._set_flags(ids, 'D', 'Done')

    @action('mark_failed', 'Mark as Failed', 'Mark the selected jobs as Failed?')
    def action_mark_failed(self, ids):
        self._set_flags(ids, 'F', 'Failed')



class DataSourceView(BaseModelView):
    """CRUD view for DataSource — defines where raw waveform data comes from.

    URI schemes supported:
    - bare path or ``sds:///path``  → local SDS archive
    - ``fdsn://http://...``          → FDSN web service
    - ``eida://http://...``          → EIDA routing client

    Auth credentials are **never** stored here — use environment variables
    ``{auth_env}_FDSN_USER``, ``{auth_env}_FDSN_PASSWORD``,
    ``{auth_env}_FDSN_TOKEN``.
    """

    column_list        = ['ref', 'name', 'uri', 'data_structure', 'network_code', 'channels', 'archive_format', 'auth_env']
    column_searchable_list = ['name', 'uri']
    column_sortable_list   = ['ref', 'name']
    column_labels      = {
        'ref':            'ID',
        'name':           'Name',
        'uri':            'URI',
        'data_structure': 'Data Structure',
        'auth_env':       'Auth Env Prefix',
    }
    column_descriptions = {
        'uri':            'Bare path, sds:///path, fdsn://http://..., or eida://http://...',
        'data_structure': 'SDS sub-path format for local sources (SDS, BUD, etc.)',
        'network_code':   'Network code override for PDF/custom archive structures ("*" = any)',
        'channels':       'Comma-separated channel filter for scan_archive ("*" = all)',
        'archive_format': 'Force ObsPy read format for local/SDS sources (empty = auto-detect)',
        'auth_env':       'Prefix for env vars: {prefix}_FDSN_USER, {prefix}_FDSN_TOKEN',
    }
    form_columns = ['name', 'uri', 'data_structure', 'network_code', 'channels', 'archive_format', 'auth_env']

    def __init__(self, session, *args, **kwargs):
        from .msnoise_table_def import DataSource
        super(DataSourceView, self).__init__(DataSource, session, *args, **kwargs)

    def on_model_change(self, form, model, is_created):
        from .core.stations import validate_data_source
        validate_data_source(uri=model.uri, data_structure=model.data_structure)

    def on_model_delete(self, model):
        from flask_admin.babel import gettext as _g  # noqa: F401
        if model.ref == 1:
            raise ValueError("DataSource 1 is the project default and cannot be "
                             "deleted (stations without an explicit source use it).")
        n = self.session.query(schema.Station).filter(
            schema.Station.data_source_id == model.ref).count()
        if n:
            raise ValueError(f"DataSource {model.ref} is used by {n} station(s); "
                             f"reassign them first.")

    def after_model_change(self, form, model, is_created):
        action = 'Created' if is_created else 'Updated'
        flash(f"{action} DataSource {model.name!r} (id={model.ref})", 'success')




class DataAvailabilityView(BaseModelView):
    """Simplified data availability management"""

    column_list = ['ref', 'net', 'sta', 'loc', 'chan', 'starttime', 'endtime', 'samplerate', 'flag']
    column_searchable_list = ['net', 'sta', 'loc', 'chan', 'file']
    column_filters = ['net', 'sta', 'chan', 'flag']
    column_sortable_list = ['ref', 'net', 'sta', 'starttime', 'endtime', 'samplerate']

    # Read-only view
    can_create = False
    can_edit = False
    can_delete = False

    def __init__(self, session, *args, **kwargs):
        super(DataAvailabilityView, self).__init__(schema.DataAvailability, session, *args, **kwargs)


class WorkflowStepView(BaseModelView):
    """Workflow step management"""

    column_list = ['step_id', 'step_name', 'category', 'set_number', 'is_active', 'created_at']
    column_searchable_list = ['step_name', 'category']
    column_filters = ['category', 'is_active']
    column_sortable_list = ['step_id', 'step_name', 'category', 'set_number', 'created_at']

    form_columns = ['step_name', 'category', 'set_number', 'description', 'is_active']

    column_descriptions = {
        'step_name': 'Unique name for this workflow step',
        'category': 'Configuration category (preprocess, cc, filter, stack, etc.)',
        'set_number': 'Configuration set number',
        'description': 'Optional description of what this step does',
    }

    # Custom column formatters
    column_formatters = dict(BaseModelView.column_formatters, **{
        'category': lambda view, context, model, name: _badge(model.category),
        'is_active': lambda view, context, model, name: '✓' if model.is_active else '✗',
    })

    # Steps are created from config sets (Workflow Builder / YAML); here
    # only the description and the active flag are edited.
    can_create = False
    form_columns = ['description', 'is_active']

    def __init__(self, session, *args, **kwargs):
        super(WorkflowStepView, self).__init__(schema.WorkflowStep, session, *args, **kwargs)

    def on_model_delete(self, model):
        n = self.session.query(schema.Job).filter(
            schema.Job.step_id == model.step_id).count()
        if n:
            raise ValueError(f"Step {model.step_name} has {n} job(s). Delete its "
                             f"config set with cascade (Configuration Sets) to "
                             f"remove the step and its jobs together.")
        from .core.workflow import delete_link_scopes
        _links = self.session.query(schema.WorkflowLink.link_id).filter(
            (schema.WorkflowLink.from_step_id == model.step_id) |
            (schema.WorkflowLink.to_step_id == model.step_id))
        delete_link_scopes(self.session, link_ids=[l for (l,) in _links],
                           step_ids=[model.step_id])
        self.session.query(schema.WorkflowLink).filter(
            (schema.WorkflowLink.from_step_id == model.step_id) |
            (schema.WorkflowLink.to_step_id == model.step_id)).delete(
            synchronize_session=False)


class WorkflowLinkView(BaseModelView):
    """Workflow link management with smart step selection"""

    column_list = ['link_id', 'from_step', 'to_step', 'link_type', 'is_active', 'created_at']
    column_searchable_list = ['link_type']
    column_filters = ['link_type', 'is_active']
    column_sortable_list = ['link_id', 'from_step_id', 'to_step_id', 'link_type', 'created_at']

    form_columns = ['from_step_id', 'to_step_id', 'link_type', 'is_active']

    # Render FK integer columns as select dropdowns instead of plain integer inputs
    form_overrides = {
        'from_step_id': SelectField,
        'to_step_id': SelectField,
    }
    form_args = {
        'from_step_id': {'label': 'From Step', 'coerce': int},
        'to_step_id': {'label': 'To Step', 'coerce': int},
    }

    column_descriptions = {
        'from_step_id': 'Source workflow step',
        'to_step_id': 'Target workflow step',
        'link_type': 'Type of connection (default, conditional, etc.)',
    }

    create_template = 'admin/workflowlink_create.html'
    edit_template   = 'admin/workflowlink_edit.html'

    # Custom column formatters
    column_formatters = dict(BaseModelView.column_formatters, **{
        'from_step': lambda view, context, model, name: model.from_step.step_name if model.from_step else '',
        'to_step': lambda view, context, model, name: model.to_step.step_name if model.to_step else '',
        'link_type': lambda view, context, model, name: _badge(model.link_type, 'secondary'),
        'is_active': lambda view, context, model, name: '✓' if model.is_active else '✗',
    })

    def __init__(self, session, *args, **kwargs):
        super(WorkflowLinkView, self).__init__(schema.WorkflowLink, session, *args, **kwargs)

    def _step_choices(self):
        steps = self.session.query(schema.WorkflowStep).filter(
            schema.WorkflowStep.is_active.is_(True)
        ).order_by(schema.WorkflowStep.step_name).all()
        return steps

    def _build_choices(self, steps):
        return [(s.step_id, f"{s.step_name}  ({s.category}:{s.set_number})") for s in steps]

    def _prepare_form(self, form):
        steps = self._step_choices()
        choices = self._build_choices(steps)
        form.from_step_id.choices = choices
        form.to_step_id.choices = choices
        return form

    def create_form(self, obj=None):
        return self._prepare_form(super().create_form(obj))

    def edit_form(self, obj=None):
        return self._prepare_form(super().edit_form(obj))

    def _extra_template_args(self):
        steps = self._step_choices()
        step_categories = {s.step_id: s.category for s in steps}
        return {
            'workflow_chains': {k: (v['next_steps'] if isinstance(v, dict) else v)
                                for k, v in _get_workflow_chains().items()},
            'step_categories': step_categories,
        }

    def render(self, template, **kwargs):
        kwargs.update(self._extra_template_args())
        return super().render(template, **kwargs)

    def validate_form(self, form):
        if not super().validate_form(form):
            return False
        from .core.workflow import validate_workflow_link
        from_f = getattr(form, 'from_step_id', None)
        to_f = getattr(form, 'to_step_id', None)
        if from_f is None or to_f is None:
            return True
        existing = self.session.query(schema.WorkflowLink).filter_by(
            from_step_id=from_f.data, to_step_id=to_f.data).first()
        if existing and request.endpoint and request.endpoint.endswith('create_view'):
            to_f.errors.append("This link already exists.")
            return False
        try:
            validate_workflow_link(self.session, from_f.data, to_f.data)
        except ValueError as e:
            to_f.errors.append(str(e))
            return False
        return True


# ============================================================================
# Main Application Setup
# ============================================================================

def create_admin_app():
    """Create and configure the Flask-Admin application"""

    # Initialize Flask-Admin. flask-admin 2.x removed template_mode/base_template
    # in favour of theme objects; support both generations.
    from flask_admin.theme import Bootstrap4Theme
    admin = Admin(app, name='MSNoise Admin · tables',
                  theme=Bootstrap4Theme(swatch='cerulean'))


    admin.add_view(DataSourceView(db_session, name='Data Sources', endpoint='data_sources', category='Configuration'))
    admin.add_view(StationView(db_session, name='Stations', category='Configuration'))
    admin.add_view(DataAvailabilityView(db_session, name='Data Availability', category='Data'))

    # Add workflow views
    admin.add_view(WorkflowStepView(db_session, name='Workflow Steps', category='Workflow'))
    admin.add_view(WorkflowLinkView(db_session, name='Workflow Links', category='Workflow'))

    admin.add_view(JobView(db_session, name='Jobs', category='Processing'))

    admin.add_view(ConfigView(db_session, name='Configuration (Expert)', category='Expert'))


    return admin


# ============================================================================
# Main Entry Point
# ============================================================================

def main(port=5000, host="127.0.0.1", debug=False):
    """Start the MSNoise admin interface.

    :param host: interface to bind. The default ``127.0.0.1`` only accepts
        connections from this machine. The admin has **no authentication**:
        binding another interface exposes it (and the database) to the
        network.
    :param debug: enable the Werkzeug debugger (never on a shared host: it
        allows remote code execution).
    """
    logger.info("Starting MSNoise Admin Interface")
    if host not in ("127.0.0.1", "localhost", "::1"):
        logger.warning(f"Admin bound to {host}: it has no authentication; "
                       f"anyone who can reach this port can change the project.")
    if debug:
        logger.warning("Debug mode: the Werkzeug debugger allows code execution.")

    # Create admin interface
    get_app()

    # Configure Flask app
    app.config['TEMPLATES_AUTO_RELOAD'] = True
    app.config['SEND_FILE_MAX_AGE_DEFAULT'] = 0

    # Add template filters
    @app.template_filter('datetime')
    def datetime_filter(value):
        if value is None:
            return ''
        return value.strftime('%Y-%m-%d %H:%M:%S')

    # Error handlers
    @app.errorhandler(404)
    def not_found(error):
        return render_template_string('<h1>Page not found</h1>'), 404

    @app.errorhandler(500)
    def internal_error(error):
        db_session.rollback()
        return render_template_string('<h1>Internal server error</h1>'), 500

    # Cleanup
    @app.teardown_appcontext
    def shutdown_session(exception=None):
        db_session.close()

    # Start the application
    try:
        app.run(host=host, port=port, debug=debug)
    except KeyboardInterrupt:
        logger.info("Shutting down MSNoise Admin Interface")
    finally:
        db_session.close()


if __name__ == '__main__':
    main()
