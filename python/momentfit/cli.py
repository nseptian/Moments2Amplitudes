"""CLI entry point for the MomentFit workflow."""

from __future__ import annotations

from .runner import main

__all__ = ["main"]

if __name__ == "__main__":
    main()
