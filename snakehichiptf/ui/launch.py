#!/usr/bin/env python
# -*- coding: utf-8 -*-

import importlib.util
import subprocess
import sys
from importlib import resources

def main():
    # The GUI needs Streamlit, which is optional and not installed with the pipeline
    if importlib.util.find_spec("streamlit") is None:
        sys.exit("[ERROR] The SnakeHichipTF GUI needs Streamlit, which is not installed by default. "
                 "Install it in this environment with\n    pip install streamlit\nand run snakehichiptf-ui again.")
    # robust way to locate packaged file
    app_path = resources.files("snakehichiptf.ui").joinpath("stl_app.py")
    cmd = [
        "streamlit", "run", str(app_path),
        "--browser.gatherUsageStats", "false",
    ]
    raise SystemExit(subprocess.call(cmd))

if __name__ == "__main__":
    main()