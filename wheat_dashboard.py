"""
Backward-compatible launcher.

SPADE's application file is now `spade_app.py`. This file only forwards to it,
so `streamlit run wheat_dashboard.py` keeps working for existing users.
"""
import os
import runpy

runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "spade_app.py"),
               run_name="__main__")
