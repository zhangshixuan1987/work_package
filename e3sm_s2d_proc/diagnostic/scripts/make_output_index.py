#!/usr/bin/env python
"""Make the whole OUTPUT_ROOT tree web-readable and rebuild its index.html (util/output_index.py).

The notebooks do this for their own outputs in their last cell (rc.publish_outputs); run this after a
notebook stopped early or files were added by hand:  python scripts/make_output_index.py [OUTPUT_ROOT]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util import output_index  # noqa: E402

root = Path(sys.argv[1]) if len(sys.argv) > 1 else output_index.OUTPUT_ROOT
output_index.make_web_readable(root)
output_index.build_index(root)
