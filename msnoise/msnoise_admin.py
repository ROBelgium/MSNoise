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

import datetime
import os

from flask import Flask, request, redirect, url_for, flash, jsonify, render_template_string
from flask_admin import Admin, BaseView, expose, AdminIndexView
from flask_admin.contrib.sqla import ModelView
from flask_admin.actions import action
from flask_babel import Babel, gettext, ngettext
from markupsafe import Markup
from sqlalchemy import func
from wtforms import Form, StringField, TextAreaField, SelectField, BooleanField, IntegerField, FloatField
from wtforms.validators import Optional

from .core.db import connect, get_logger
from .core.config import get_config_categories_definition
from .msnoise_table_def import declare_tables
from .core.workflow import get_workflow_chains as _get_workflow_chains

SafeMarkup = Markup


# Initialize Flask app and extensions
app = Flask(__name__)
app.config['SECRET_KEY'] = os.environ.get('SECRET_KEY', 'msnoise-admin-secret-key')
app.config['FLASK_ADMIN_SWATCH'] = 'cerulean'


def get_app():
    """Return the Flask application instance for testing.
    Ensures admin routes are registered before the app is returned.
    """
    try:
        create_admin_app()
    except Exception:
        pass  # already registered
    return app

# Babel for internationalization
babel = Babel(app)

# Database connection
db_session = connect()

# Get schema from declare_tables
schema = declare_tables()

# Logger
logger = get_logger('msnoise.admin', loglevel="INFO")

@app.route("/")
def root_redirect_to_admin():
    # Flask-Admin index lives at /admin/ (note trailing slash)
    return redirect("/admin/", code=302)

@app.route('/admin/job-stats')
def job_stats():
    """API endpoint for job statistics"""
    try:
        from .core.workflow import get_workflow_job_counts
        db = connect()

        stats = get_workflow_job_counts(db)

        return jsonify(stats)
    except Exception as e:
        return jsonify({'error': str(e)}), 500

@app.route('/admin/job-dependencies/<int:job_id>')
def job_dependencies(job_id):
    """API endpoint for job dependencies"""
    try:
        db = connect()
        job = db.query(schema.Job).filter(schema.Job.ref == job_id).first()

        if not job:
            return jsonify({'error': 'Job not found'}), 404

        dependencies = {
            'predecessors': [],
            'successors': []
        }

        if job.workflow_step:
            job_lineage = job.lineage or ""

            # Get predecessor jobs — match by (day, pair, step_id) AND lineage
            # prefix so multi-configset branches don't bleed into each other.
            for link in job.workflow_step.incoming_links:
                if link.is_active:
                    from .core.workflow import _lineage_id_for
                    _pred_lin = job_lineage.rsplit('/', 1)[0] if '/' in job_lineage else None
                    _pred_lin_id = _lineage_id_for(db, _pred_lin) if _pred_lin else None
                    pred_jobs = db.query(schema.Job).filter(
                        schema.Job.day == job.day,
                        schema.Job.pair == job.pair,
                        schema.Job.step_id == link.from_step_id,
                        schema.Job.lineage_id == _pred_lin_id if _pred_lin_id is not None else schema.Job.lineage_id.isnot(None),
                    ).all()

                    for pred_job in pred_jobs:
                        dependencies['predecessors'].append({
                            'id': pred_job.ref,
                            'step_name': pred_job.workflow_step.step_name if pred_job.workflow_step else 'Unknown',
                            'flag': pred_job.flag
                        })

            # Get successor jobs — match by lineage that starts with current
            for link in job.workflow_step.outgoing_links:
                if link.is_active:
                    succ_jobs = db.query(schema.Job).filter(
                        schema.Job.day == job.day,
                        schema.Job.pair == job.pair,
                        schema.Job.step_id == link.to_step_id,
                        schema.Job.lineage.startswith(job_lineage + '/') if job_lineage else schema.Job.lineage.isnot(None),
                    ).all()

                    for succ_job in succ_jobs:
                        dependencies['successors'].append({
                            'id': succ_job.ref,
                            'step_name': succ_job.workflow_step.step_name if succ_job.workflow_step else 'Unknown',
                            'flag': succ_job.flag
                        })

        return jsonify(dependencies)
    except Exception as e:
        return jsonify({'error': str(e)}), 500

# ============================================================================
# Base Classes and Utilities
# ============================================================================

class BaseModelView(ModelView):
    """
    Enhanced base model view with common functionality for all MSNoise models.
    Simplified from the original complex implementation.
    """

    # Common settings
    can_export = True
    can_view_details = True
    page_size = 50
    can_set_page_size = True

    # Default column formatters
    column_formatters = {
        'used': lambda view, context, model, name: SafeMarkup('✓' if model.used else '✗') if hasattr(model, 'used') else '',
    }

    def __init__(self, model, session, *args, **kwargs):
        super(BaseModelView, self).__init__(model, session, *args, **kwargs)
        self.session = session

    def get_query(self):
        """Override to add common filters"""
        return self.session.query(self.model)

    def get_count_query(self):
        """Override to add common filters"""
        return self.session.query(func.count('*')).select_from(self.model)


class MSNoiseAdminIndexView(AdminIndexView):
    """Custom admin index view with MSNoise-specific dashboard"""

    @expose('/')
    def index(self):
        """Display MSNoise dashboard"""
        # Get basic statistics
        stats = {}
        try:
            stats['stations'] = db_session.query(schema.Station).filter(schema.Station.used.is_(True)).count()
            # stats['filters'] = db_session.query(schema.Filter).filter(schema.Filter.used == True).count()
            # stats['workflow_steps'] = db_session.query(schema.WorkflowSteps).filter(schema.WorkflowSteps.used == True).count()
            stats['jobs_total'] = db_session.query(schema.Job).count()
            stats['jobs_todo'] = db_session.query(schema.Job).filter(schema.Job.flag == 'T').count()
            stats['jobs_done'] = db_session.query(schema.Job).filter(schema.Job.flag == 'D').count()
            stats['config_params'] = db_session.query(schema.Config).count()
        except Exception as e:
            logger.error(f"Error getting dashboard stats: {e}")
            stats = {}

        return self.render('admin/index.html', stats=stats)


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

    form_columns = ['name', 'category', 'set_number', 'value', 'param_type',
                    'default_value', 'description', 'units', 'possible_values']

    column_descriptions = {
        'name': 'Parameter name (e.g., maxlag, dtt_minlag)',
        'category': 'Configuration category (global, mwcs, stretching, etc.)',
        'set_number': 'Configuration set number (NULL for global configs)',
        'value': 'Current parameter value',
        'param_type': 'Data type of the parameter',
        'description': 'Description of what this parameter does',
    }

    form_choices = {
        'category': get_config_categories_definition(),
        'param_type': [
            ('str', 'String'),
            ('int', 'Integer'),
            ('float', 'Float'),
            ('bool', 'Boolean'),
        ]
    }

    # Custom column formatters
    column_formatters = dict(BaseModelView.column_formatters, **{
        'value': lambda view, context, model, name: SafeMarkup(f'<code>{model.value}</code>') if model.value else '',
        'category': lambda view, context, model, name: SafeMarkup(f'<span class="label label-info">{model.category}</span>'),
        'param_type': lambda view, context, model, name: SafeMarkup(f'<span class="label label-default">{model.param_type}</span>'),
        'set_number': lambda view, context, model, name: str(model.set_number) if model.set_number is not None else 'Global',
    })

    def __init__(self, session, *args, **kwargs):
        super(ConfigView, self).__init__(schema.Config, session, *args, **kwargs)

    def create_model(self, form):
        """Create new configuration parameter with validation"""
        try:
            model = self.model()
            form.populate_obj(model)

            # Validate value type
            if model.param_type == 'int':
                int(model.value)
            elif model.param_type == 'float':
                float(model.value)
            elif model.param_type == 'bool':
                model.value = str(model.value).lower() in ('true', 'yes', '1', 'on')

            # Validate against possible values if defined
            model.validate_value()

            self.session.add(model)
            self.session.commit()
            return model
        except Exception as e:
            self.session.rollback()
            flash(f'Failed to create configuration: {str(e)}', 'error')
            return False

    def update_model(self, form, model):
        """Update configuration parameter with validation"""
        try:
            form.populate_obj(model)

            # Validate value type
            if model.param_type == 'int':
                int(model.value)
            elif model.param_type == 'float':
                float(model.value)
            elif model.param_type == 'bool':
                model.value = str(model.value).lower() in ('true', 'yes', '1', 'on')

            # Validate against possible values if defined
            model.validate_value()

            self.session.commit()
            return True
        except Exception as e:
            self.session.rollback()
            flash(f'Failed to update configuration: {str(e)}', 'error')
            return False

    @expose('/bulk_update/', methods=['GET', 'POST'])
    def bulk_update(self):
        """Bulk update configuration parameters"""
        if request.method == 'POST':
            try:
                updates = request.form.to_dict()
                for key, value in updates.items():
                    if key.startswith('config_'):
                        config_id = int(key.split('_')[1])
                        config = self.session.query(schema.Config).get(config_id)
                        if config:
                            config.value = value
                            # Config table has no updated_at column; skip.

                self.session.commit()
                flash('Configuration updated successfully', 'success')
            except Exception as e:
                self.session.rollback()
                flash(f'Failed to update configuration: {str(e)}', 'error')

            return redirect(url_for('.index_view'))

        # GET request - show bulk update form
        configs = self.session.query(schema.Config).all()
        return self.render('admin/config_bulk_update.html', configs=configs)


# ============================================================================
# 4. Simplified Base Classes - Standard Model Views
# ============================================================================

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

    def __init__(self, session, *args, **kwargs):
        super(StationView, self).__init__(schema.Station, session, *args, **kwargs)


class JobView(BaseModelView):
    """Enhanced Job view with workflow support"""

    def __init__(self, session, *args, **kwargs):
        # Import Job model here to avoid circular imports
        from .msnoise_table_def import Job
        # Call parent with model and session
        super(JobView, self).__init__(Job, session, *args, **kwargs)

    # Update column list to include new workflow fields
    column_list = ['ref', 'day', 'pair', 'step_name', 'priority', 'jobtype', 'flag', 'lastmod']

    # Add searchable columns
    column_searchable_list = ['day', 'pair', 'jobtype']

    # Add filters for better navigation
    column_filters = ['flag', 'jobtype', 'day', 'priority']

    # Sort by priority and last modified by default
    column_default_sort = [('priority', True), ('lastmod', False)]

    # Add column labels for better readability
    column_labels = {
        'ref': 'Job ID',
        'day': 'Date',
        'pair': 'Station Pair',
        'step_name': 'Step',
        'priority': 'Priority',
        'jobtype': 'Job Type',
        'flag': 'Status',
        'lastmod': 'Last Modified'
    }

    # Add descriptions for columns
    column_descriptions = {
        'step_name': 'Workflow step name',
        'priority': 'Job priority (higher = more important)',
        'flag': 'T=Todo, I=In Progress, D=Done'
    }

    # Custom column formatting
    column_formatters = {
        'flag': lambda v, c, m, p: {
            'T': Markup('<span class="label label-warning">Todo</span>'),
            'I': Markup('<span class="label label-info">In Progress</span>'),
            'D': Markup('<span class="label label-success">Done</span>')
        }.get(m.flag, m.flag),
        'priority': lambda v, c, m, p: Markup(f'<span class="badge badge-{"danger" if m.priority > 5 else "warning" if m.priority > 0 else "default"}">{m.priority}</span>'),
        'step_name': lambda v, c, m, p: Markup(m.workflow_step.step_name if hasattr(m, 'workflow_step') and m.workflow_step else 'N/A'),

    }

    # Form configuration
    form_columns = ['day', 'pair', 'step_id', 'priority', 'jobtype', 'flag']

    # Custom query to join with WorkflowStep
    def get_query(self):
        from .msnoise_table_def import WorkflowStep
        return self.session.query(self.model).outerjoin(WorkflowStep)

    def get_count_query(self):
        from .msnoise_table_def import WorkflowStep
        from sqlalchemy import func
        return self.session.query(func.count('*')).select_from(self.model).outerjoin(WorkflowStep)

    # Add custom actions with proper decorator
    @action('reset_jobs', 'Reset Selected Jobs', 'Are you sure you want to reset the selected jobs?')
    def action_reset_jobs(self, ids):
        try:
            query = self.session.query(self.model).filter(self.model.ref.in_(ids))
            count = 0
            for job in query.all():
                job.flag = 'T'
                job.lastmod = datetime.datetime.now(datetime.timezone.utc)
                count += 1
            self.session.commit()
            flash(ngettext('Job was successfully reset.',
                           '%(count)s jobs were successfully reset.',
                           count, count=count), 'success')
        except Exception as ex:
            if not self.handle_view_exception(ex):
                raise
            flash(gettext('Failed to reset jobs. %(error)s', error=str(ex)), 'error')

    @action('mark_done', 'Mark as Done', 'Are you sure you want to mark the selected jobs as done?')
    def action_mark_done(self, ids):
        try:
            query = self.session.query(self.model).filter(self.model.ref.in_(ids))
            count = 0
            for job in query.all():
                job.flag = 'D'
                job.lastmod = datetime.datetime.now(datetime.timezone.utc)
                count += 1
            self.session.commit()
            flash(ngettext('Job was successfully marked as done.',
                           '%(count)s jobs were successfully marked as done.',
                           count, count=count), 'success')
        except Exception as ex:
            if not self.handle_view_exception(ex):
                raise
            flash(gettext('Failed to mark jobs as done. %(error)s', error=str(ex)), 'error')

    @action('mark_todo', 'Mark as Todo', 'Are you sure you want to mark the selected jobs as todo?')
    def action_mark_todo(self, ids):
        try:
            query = self.session.query(self.model).filter(self.model.ref.in_(ids))
            count = 0
            for job in query.all():
                job.flag = 'T'
                job.lastmod = datetime.datetime.now(datetime.timezone.utc)
                count += 1
            self.session.commit()
            flash(ngettext('Job was successfully marked as todo.',
                           '%(count)s jobs were successfully marked as todo.',
                           count, count=count), 'success')
        except Exception as ex:
            if not self.handle_view_exception(ex):
                raise
            flash(gettext('Failed to mark jobs as todo. %(error)s', error=str(ex)), 'error')

    # Add workflow statistics to context
    def get_list_stats(self):
        """Get job statistics"""
        from sqlalchemy import func
        counts = self.session.query(
            self.model.flag,
            func.count(self.model.ref).label('count')
        ).group_by(self.model.flag).all()

        stats = {'T': 0, 'I': 0, 'D': 0}
        for flag, count in counts:
            stats[flag] = count

        return stats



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

    def after_model_change(self, form, model, is_created):
        action = 'Created' if is_created else 'Updated'
        flash(f"{action} DataSource {model.name!r} (id={model.ref})", 'success')



class StationXMLImportView(BaseView):
    """Import stations from a StationXML file or URL.

    Parses the inventory with ObsPy and creates or updates Station rows.
    Optionally assigns the imported stations to a specific DataSource.
    """

    @expose('/', methods=['GET', 'POST'])
    def index(self):
        from flask import request
        from .core.stations import import_stationxml, list_data_sources
        from .core.db import connect

        result = None
        db = connect()
        # Convert to plain dicts immediately so Jinja2 can access attributes
        # after the session is closed (avoids DetachedInstanceError).
        data_sources = [
            {"ref": ds.ref, "name": ds.name, "uri": ds.uri,
             "data_structure": ds.data_structure, "network_code": ds.network_code,
             "channels": ds.channels, "archive_format": ds.archive_format,
             "auth_env": ds.auth_env}
            for ds in list_data_sources(db)
        ]

        if request.method == 'POST':
            url    = request.form.get('url', '').strip()
            ds_id  = request.form.get('data_source_id') or None
            if ds_id:
                ds_id = int(ds_id)
            file_obj = request.files.get('file')

            try:
                if file_obj and file_obj.filename:
                    import os as _os
                    import tempfile
                    suffix = _os.path.splitext(file_obj.filename)[1] or '.xml'
                    with tempfile.NamedTemporaryFile(suffix=suffix, delete=False) as tmp:
                        file_obj.save(tmp.name)
                        created, updated, saved_path = import_stationxml(
                            db, tmp.name, data_source_id=ds_id,
                            save_to_response_path=True)
                    _os.unlink(tmp.name)
                elif url:
                    created, updated, saved_path = import_stationxml(
                        db, url, data_source_id=ds_id,
                        save_to_response_path=True)
                else:
                    db.close()
                    return self.render('admin/import_stationxml.html',
                                       data_sources=data_sources,
                                       result={'cls': 'warning',
                                               'msg': 'Provide a URL or upload a file.'})
                msg = f'Import complete: {created} station(s) created, {updated} updated.'
                if saved_path:
                    msg += f' Inventory saved to {saved_path}.'
                result = {'cls': 'success', 'msg': msg}
            except Exception as exc:
                result = {'cls': 'danger', 'msg': f'Import failed: {exc}'}
            finally:
                db.close()
        else:
            db.close()

        return self.render('admin/import_stationxml.html',
                           data_sources=data_sources, result=result)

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


class ConfigSetView(BaseView):
    """
    View for managing configuration sets as single forms.
    Allows editing all parameters in a set together.
    """

    def __init__(self, session, *args, **kwargs):
        super(ConfigSetView, self).__init__(*args, **kwargs)
        self.session = session

    @expose('/')
    def index(self):
        """Display all configuration sets grouped by category"""

        """Display all configuration sets grouped by category"""
        from .core.config import get_config_sets_organized

        ordered_categories = get_config_sets_organized(self.session)

        return self.render('admin/config_sets_index.html',
                           categories=ordered_categories)


    @expose('/create/<category>/', methods=['GET', 'POST'])
    def create_set(self, category):
        """Create a new configuration set for a category"""

        from .core.config import create_config_set
        set_number = create_config_set(self.session, category)


        if set_number is not None:
            self.session.commit()
            flash(f'Configuration set "{category}" #{set_number} created successfully', 'success')
            return redirect(url_for('.edit_set', category=category, set_number=set_number))

        return

    @expose('/view/<category>/<int:set_number>/')
    def view_set(self, category, set_number):
        """View configuration set in read-only mode"""

        # Get all configs for this category and set
        configs = self.session.query(schema.Config).filter(
            schema.Config.category == category,
            schema.Config.set_number == set_number
        ).order_by(schema.Config.name).all()

        if not configs:
            flash(f'Configuration set "{category}" #{set_number} not found', 'error')
            return redirect(url_for('.index'))

        # Group configs by logical sections if needed
        config_groups = {}
        for config in configs:
            config.description = Markup(config.description)
            # You can add logic here to group configs by prefix or type
            group_name = "Configuration Parameters"
            if group_name not in config_groups:
                config_groups[group_name] = []

            config_groups[group_name].append(config)

        return self.render('admin/config_set_view.html',
                           category=category,
                           set_number=set_number,
                           configs=configs,
                           config_groups=config_groups)


    @expose('/edit/<category>/<int:set_number>/', methods=['GET', 'POST'])
    def edit_set(self, category, set_number):
        """Edit a complete configuration set as a single form"""

        # Get all config parameters for this set
        configs = self.session.query(schema.Config).filter(
            schema.Config.category == category,
            schema.Config.set_number == set_number
        ).order_by(schema.Config.name).all()

        if not configs:
            flash(f'Configuration set "{category}" #{set_number} not found', 'error')
            return redirect(url_for('.index'))

        # Create dynamic form class
        form_class = self._create_dynamic_form(configs)
        # Initialize form with request data for POST requests
        if request.method == 'POST':
            form = form_class(request.form)
        else:
            form = form_class()

        if request.method == 'POST' and form.validate():
            try:
                # Update all config values
                for config in configs:
                    field_name = f"param_{config.ref}"
                    if hasattr(form, field_name):
                        field = getattr(form, field_name)
                        new_value = field.data

                        # Handle different field types and preserve existing values if new value is empty
                        if config.param_type == 'bool':
                            # For boolean fields
                            if isinstance(field, BooleanField):
                                # WTForms BooleanField returns True/False
                                new_value = 'Y' if new_value else 'N'
                            elif isinstance(field, SelectField):
                                # SelectField for boolean with Y/N choices
                                new_value = str(new_value) if new_value else config.value
                            else:
                                new_value = str(new_value) if new_value else config.value
                        elif config.param_type == 'int':
                            if new_value is not None and str(new_value).strip():
                                try:
                                    new_value = str(int(new_value))
                                except (ValueError, TypeError):
                                    # Keep original value if conversion fails
                                    new_value = config.value
                            else:
                                # Keep original value if empty
                                new_value = config.value
                        elif config.param_type == 'float':
                            if new_value is not None and str(new_value).strip():
                                try:
                                    new_value = str(float(new_value))
                                except (ValueError, TypeError):
                                    # Keep original value if conversion fails
                                    new_value = config.value
                            else:
                                # Keep original value if empty
                                new_value = config.value
                        else:  # string type
                            if new_value is not None:
                                new_value = str(new_value).strip()
                                # Allow empty strings for string fields
                            else:
                                new_value = config.value

                        # Only update if we have a valid new value
                        if new_value is not None:
                            config.value = new_value
                            # Config table has no updated_at column; skip.

                            # Validate against possible values (only for non-empty values)
                            if new_value.strip():
                                try:
                                    config.validate_value()
                                except ValueError as ve:
                                    flash(f'Validation error for {config.name}: {str(ve)}', 'error')
                                    raise ve
                            # flash(f'Updated parameter "{config.name}"="{new_value}"', 'success')
                            self.session.commit()
                self.session.commit()
                flash(f'Configuration set "{category}" #{set_number} updated successfully', 'success')
                return redirect(url_for('.view_set', category=category, set_number=set_number))

            except Exception as e:
                self.session.rollback()
                flash(f'Error updating configuration: {str(e)}', 'error')

        else:
            # Populate form with current values (GET request or validation failed)
            for config in configs:
                config.description = Markup(config.description)
                field_name = f"param_{config.ref}"
                if hasattr(form, field_name):
                    field = getattr(form, field_name)
                    current_value = config.value if config.value is not None else ''
                    field.description = config.description
                    if config.param_type == 'bool':
                        # Handle boolean conversion for different formats
                        if isinstance(field, BooleanField):
                            field.data = current_value.upper() in ('Y', 'TRUE', 'YES', '1', 'ON')
                        else:  # SelectField for boolean
                            field.data = current_value
                    elif config.param_type in ['int', 'float']:
                        try:
                            if current_value and str(current_value).strip():
                                if config.param_type == 'float':
                                    field.data = float(current_value)
                                else:
                                    field.data = int(current_value)
                            else:
                                field.data = None
                        except (ValueError, TypeError):
                            # If conversion fails, set as string for display
                            field.data = current_value
                    else:
                        field.data = current_value

            # Show validation errors if any
            if request.method == 'POST':
                for field_name, errors in form.errors.items():
                    for error in errors:
                        flash(f'Validation error in {field_name}: {error}', 'error')

        return self.render('admin/config_set_edit.html',
                           form=form,
                           configs=configs,
                           category=category,
                           set_number=set_number)

    @expose('/copy/<category>/<int:set_number>/', methods=['GET', 'POST'])
    def copy_set(self, category, set_number):
        """Copy a configuration set to create a new one"""

        if request.method == 'POST':
            new_category = request.form.get('new_category', category)
            new_set_number = int(request.form.get('new_set_number', set_number + 1))

            try:
                # Check if target already exists
                existing = self.session.query(schema.Config).filter(
                    schema.Config.category == new_category,
                    schema.Config.set_number == new_set_number
                ).first()

                if existing:
                    flash(f'Configuration set "{new_category}" #{new_set_number} already exists', 'error')
                    return redirect(url_for('.index'))

                # Get source configs
                source_configs = self.session.query(schema.Config).filter(
                    schema.Config.category == category,
                    schema.Config.set_number == set_number
                ).all()

                if not source_configs:
                    flash('Source configuration set not found', 'error')
                    return redirect(url_for('.index'))

                # Copy configs
                for config in source_configs:
                    new_config = schema.Config(
                        name=config.name,
                        category=new_category,
                        set_number=new_set_number,
                        value=config.value,
                        param_type=config.param_type,
                        default_value=config.default_value,
                        description=config.description,
                        units=config.units,
                        possible_values=config.possible_values,
                    )
                    self.session.add(new_config)

                self.session.commit()
                flash(f'Configuration set copied to "{new_category}" #{new_set_number}', 'success')
                return redirect(url_for('.edit_set', category=new_category, set_number=new_set_number))

            except Exception as e:
                self.session.rollback()
                flash(f'Error copying configuration: {str(e)}', 'error')

        return self.render('admin/config_set_copy.html',
                           category=category,
                           set_number=set_number)

    @expose('/delete/<category>/<int:set_number>/', methods=['POST'])
    def delete_set(self, category, set_number):
        """Delete a configuration set"""

        try:
            deleted_count = self.session.query(schema.Config).filter(
                schema.Config.category == category,
                schema.Config.set_number == set_number
            ).delete()
            self.session.commit()
            if deleted_count > 0:
                self.session.commit()
                flash(f'Configuration set "{category}" #{set_number} deleted ({deleted_count} parameters)', 'success')
            else:
                flash(f'Configuration set "{category}" #{set_number} not found', 'error')

        except Exception as e:
            self.session.rollback()
            flash(f'Error deleting configuration: {str(e)}', 'error')

        return redirect(url_for('.index'))

    def _create_dynamic_form(self, configs):
        """Create a dynamic WTForms class based on config parameters"""

        class DynamicConfigForm(Form):
            pass

        for config in configs:
            field_name = f"param_{config.ref}"

            # Determine field type based on param_type
            if config.param_type == 'int':
                field = IntegerField(
                    label=config.name,
                    description=config.description,
                    validators=[Optional()]  # Make all fields optional to prevent erasure
                )
            elif config.param_type == 'float':
                field = FloatField(
                    label=config.name,
                    description=config.description,
                    validators=[Optional()]  # Make all fields optional to prevent erasure
                )
            elif config.param_type == 'bool':
                # Check if we should use a dropdown or checkbox
                field = BooleanField(
                    label=config.name,
                    description=config.description
                )
            else:  # string type
                # Check if there are possible values (dropdown)
                if config.possible_values:
                    # Parse possible values and ensure current value is included
                    possible_vals = [v.strip() for v in config.possible_values.split('/') if v.strip()]

                    # Make sure the current value is in the choices (for validation)
                    current_value = config.value.strip() if config.value else ''
                    if current_value and current_value not in possible_vals:
                        possible_vals.append(current_value)

                    # Create choices as (value, label) tuples
                    choices = [(v, v) for v in possible_vals]

                    # Add empty choice for optional fields
                    if not current_value or 'optional' in (config.description or '').lower():
                        choices.insert(0, ('', '-- Select --'))

                    field = SelectField(
                        label=config.name,
                        description=config.description,
                        choices=choices,
                        validators=[Optional()]
                    )
                else:
                    # Long text or regular string
                    if config.description and len(config.description) > 100:
                        field = TextAreaField(
                            label=config.name,
                            description=config.description,
                            validators=[Optional()]
                        )
                    else:
                        field = StringField(
                            label=config.name,
                            description=config.description,
                            validators=[Optional()]
                        )

            # # Add units to description if available
            # if config.units:
            #     current_desc = field.description or ""
            #     field.description = f"{current_desc} (Units: {config.units})".strip()
            #
            # # Add possible values to description if available and not already a select field
            # if config.possible_values and not isinstance(field, SelectField):
            #     current_desc = field.description or ""
            #     field.description = f"{current_desc} Possible values: {config.possible_values}".strip()

            setattr(DynamicConfigForm, field_name, field)

        return DynamicConfigForm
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
        'category': lambda view, context, model, name: SafeMarkup(f'<span class="label label-info">{model.category}</span>'),
        'is_active': lambda view, context, model, name: SafeMarkup('✓' if model.is_active else '✗'),
    })

    def __init__(self, session, *args, **kwargs):
        super(WorkflowStepView, self).__init__(schema.WorkflowStep, session, *args, **kwargs)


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
        'link_type': lambda view, context, model, name: SafeMarkup(f'<span class="label label-default">{model.link_type}</span>'),
        'is_active': lambda view, context, model, name: SafeMarkup('✓' if model.is_active else '✗'),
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

    def create_model(self, form):
        from_id = form.from_step_id.data
        to_id   = form.to_step_id.data
        existing = self.session.query(schema.WorkflowLink).filter_by(
            from_step_id=from_id, to_step_id=to_id
        ).first()
        if existing:
            from_step = self.session.query(schema.WorkflowStep).get(from_id)
            to_step   = self.session.query(schema.WorkflowStep).get(to_id)
            flash(
                f'A link from "{from_step.step_name}" to "{to_step.step_name}" already exists.',
                'error'
            )
            return False
        return super().create_model(form)

    def validate_form(self, form):
        if not super().validate_form(form):
            return False
        from_id = getattr(form, 'from_step_id', None)
        to_id   = getattr(form, 'to_step_id',   None)
        if from_id is None or to_id is None:
            return True
        from_step = self.session.query(schema.WorkflowStep).get(from_id.data)
        to_step   = self.session.query(schema.WorkflowStep).get(to_id.data)
        if from_step is None or to_step is None:
            return True
        if from_step.step_id == to_step.step_id:
            to_id.errors.append("A step cannot link to itself.")
            return False
        _wc = _get_workflow_chains()
        _entry = _wc.get(from_step.category, {})
        allowed = _entry.get('next_steps', []) if isinstance(_entry, dict) else _entry
        if to_step.category not in allowed:
            terminal = not allowed
            hint = ("This is a terminal step — no outgoing links allowed."
                    if terminal else
                    f"Allowed targets for '{from_step.category}': {', '.join(allowed)}.")
            to_id.errors.append(
                f"Invalid link: {from_step.category} → {to_step.category} is not permitted. {hint}"
            )
            return False
        return True

class WorkflowBuilderView(BaseView):
    """
    Visual workflow builder interface
    """

    def __init__(self, session, *args, **kwargs):
        super(WorkflowBuilderView, self).__init__(*args, **kwargs)
        self.session = session

    @expose('/')
    def index(self):
        """Display workflow builder interface"""
        from .core.workflow import get_workflow_graph

        # Get workflow graph data
        graph_data = get_workflow_graph(self.session)

        return self.render('admin/workflow_builder.html',
                           graph_data=graph_data)

    @expose('/create_step', methods=['POST'])
    def create_step(self):
        """Create a new workflow step"""
        from .core.workflow import create_workflow_step

        step_name = request.form.get('step_name')
        category = request.form.get('category')
        set_number = int(request.form.get('set_number'))
        description = request.form.get('description')

        try:
            create_workflow_step(self.session, step_name, category, set_number, description)
            flash(f'Workflow step "{step_name}" created successfully', 'success')
        except Exception as e:
            flash(f'Error creating workflow step: {str(e)}', 'error')

        return redirect(url_for('.index'))

    @expose('/create_link', methods=['POST'])
    def create_link(self):
        """Create a new workflow link"""
        from .core.workflow import create_workflow_link

        from_step_id = int(request.form.get('from_step_id'))
        to_step_id = int(request.form.get('to_step_id'))
        link_type = request.form.get('link_type', 'default')

        try:
            create_workflow_link(self.session, from_step_id, to_step_id, link_type)
            flash('Workflow link created successfully', 'success')
        except Exception as e:
            flash(f'Error creating workflow link: {str(e)}', 'error')

        return redirect(url_for('.index'))

    @expose('/create_steps_from_configs', methods=['POST'])
    def create_steps_from_configs(self):
        """Create workflow steps automatically from all existing config sets"""
        from .core.workflow import create_workflow_steps_from_config_sets

        created_count, existing_count, error_message = create_workflow_steps_from_config_sets(
            self.session
        )

        if error_message:
            flash(f'Error creating workflow steps: {error_message}', 'error')
        else:
            if created_count > 0:
                flash(f'Created {created_count} workflow steps from config sets', 'success')
            if existing_count > 0:
                flash(f'{existing_count} workflow steps already existed', 'info')
            if created_count == 0 and existing_count == 0:
                flash('No config sets found to create workflow steps from', 'warning')

        return redirect(url_for('.index'))

    @expose('/create_links_from_steps', methods=['POST'])
    def create_links_from_steps(self):
        """Create workflow links automatically from existing workflow steps"""
        from .core.workflow import create_workflow_links_from_steps

        created_count, existing_count, error_message = create_workflow_links_from_steps(
            self.session
        )

        if error_message:
            flash(f'Error creating workflow links: {error_message}', 'error')
        else:
            if created_count > 0:
                flash(f'Created {created_count} workflow links automatically', 'success')
            if existing_count > 0:
                flash(f'{existing_count} workflow links already existed', 'info')
            if created_count == 0 and existing_count == 0:
                flash('No workflow steps found to create links between', 'warning')

        return redirect(url_for('.index'))

CONFIG_BULK_UPDATE_TEMPLATE = """
{% extends 'admin/base.html' %}

{% block body %}
<div class="container-fluid">
    <h2>Bulk Configuration Update</h2>
    
    <form method="post">
        {% for config in configs %}
        <div class="form-group">
            <label>{{ config.name }} ({{ config.category }})</label>
            <input type="text" name="config_{{ config.ref }}" value="{{ config.value }}" class="form-control">
            <small class="help-block">{{ config.description }}</small>
        </div>
        {% endfor %}
        
        <button type="submit" class="btn btn-primary">Update All</button>
    </form>
</div>
{% endblock %}
"""

MSNOISE_INDEX_TEMPLATE = """
{% extends 'admin/index.html' %}

{% block body %}
<div class="container-fluid">
    <h2>MSNoise Dashboard</h2>
    
    <div class="row">
        <div class="col-md-3">
            <div class="panel panel-primary">
                <div class="panel-heading">Stations</div>
                <div class="panel-body">
                    <h3>{{ stats.get('stations', 0) }}</h3>
                    <p>Active stations</p>
                </div>
            </div>
        </div>
       
        
        <div class="col-md-3">
            <div class="panel panel-success">
                <div class="panel-heading">Workflows</div>
                <div class="panel-body">
                    <h3>{{ stats.get('workflow_steps', 0) }}</h3>
                    <p>Active workflow steps</p>
                </div>
            </div>
        </div>
        
        <div class="col-md-3">
            <div class="panel panel-warning">
                <div class="panel-heading">Jobs</div>
                <div class="panel-body">
                    <h3>{{ stats.get('jobs_todo', 0) }} / {{ stats.get('jobs_total', 0) }}</h3>
                    <p>Todo / Total jobs</p>
                </div>
            </div>
        </div>
    </div>
</div>
{% endblock %}
"""



# ============================================================================
# Main Application Setup
# ============================================================================

def create_admin_app():
    """Create and configure the Flask-Admin application"""

    # Initialize Flask-Admin. flask-admin 2.x removed template_mode/base_template
    # in favour of theme objects; support both generations.
    admin_kwargs = dict(name='MSNoise Admin', index_view=MSNoiseAdminIndexView())
    try:
        from flask_admin.theme import Bootstrap4Theme  # flask-admin >= 2
        admin_kwargs["theme"] = Bootstrap4Theme()
    except ImportError:  # flask-admin 1.x
        admin_kwargs["template_mode"] = 'bootstrap3'
        admin_kwargs["base_template"] = 'admin/base.html'
    admin = Admin(app, **admin_kwargs)

    # Add model views
    # admin.add_view(FilterView(db_session, name='Filters', category='Configuration'))

    admin.add_view(ConfigSetView(db_session, name='Configuration Sets', endpoint='config_sets', category='Configuration'))
    admin.add_view(DataSourceView(db_session, name='Data Sources', endpoint='data_sources', category='Configuration'))
    admin.add_view(StationView(db_session, name='Stations', category='Configuration'))
    admin.add_view(StationXMLImportView(name='Import StationXML', endpoint='import_stationxml', category='Configuration'))
    admin.add_view(DataAvailabilityView(db_session, name='Data Availability', category='Data'))

    # Add workflow views
    admin.add_view(WorkflowStepView(db_session, name='Workflow Steps', category='Workflow'))
    admin.add_view(WorkflowLinkView(db_session, name='Workflow Links', category='Workflow'))
    admin.add_view(
        WorkflowBuilderView(db_session, name='Workflow Builder', endpoint='workflow_builder', category='Workflow'))

    admin.add_view(JobView(db_session, name='Jobs', category='Processing'))

    admin.add_view(ConfigView(db_session, name='Configuration (Expert)', category='Expert'))
    # Add API view
    # admin.add_view(WorkflowAPIView(name='Workflow API', category='API'))

    # Add custom templates
    app.jinja_env.globals['CONFIG_BULK_UPDATE_TEMPLATE'] = CONFIG_BULK_UPDATE_TEMPLATE
    app.jinja_env.globals['MSNOISE_INDEX_TEMPLATE'] = MSNOISE_INDEX_TEMPLATE


    return admin


# ============================================================================
# Main Entry Point
# ============================================================================

def main(port=5099):
    """Main entry point for the MSNoise admin interface"""

    logger.info("Starting MSNoise Admin Interface")

    # Create admin interface
    create_admin_app()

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
        app.run(host='0.0.0.0', port=port, debug=True)
    except KeyboardInterrupt:
        logger.info("Shutting down MSNoise Admin Interface")
    finally:
        db_session.close()


if __name__ == '__main__':
    main()
