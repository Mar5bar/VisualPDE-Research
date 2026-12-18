"""The hub: a local web interface for every backend (docs/decisions/0006-hub.md)."""

from __future__ import annotations

from .server import serve

__all__ = ["serve"]
