"""``python -m visualpde_research``, the same as the ``visualpde-research`` command."""

from __future__ import annotations

import sys

from .cli import main

sys.exit(main())
