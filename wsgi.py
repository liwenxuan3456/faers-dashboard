# -*- coding: utf-8 -*-
"""生产环境 WSGI 入口：gunicorn --workers 1 --threads 4 -b 0.0.0.0:$PORT wsgi:application"""
import os

from faers_dashboard import app as app_module

app_module.init(os.environ.get("FAERS_DB", "data/synthetic.db"))
application = app_module.server
