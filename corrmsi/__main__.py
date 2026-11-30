"""python -m corrmsi <check|processing|stats_report|tests> [config.yaml] [options]"""
from .run_corrmsi import cli

raise SystemExit(cli())
