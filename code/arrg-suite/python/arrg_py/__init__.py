"""Python SDK, CLI runner, and external TreeEngine adapters for `arrg-suite`."""

from .adapters import (
    BlockTreeAdapterConfig,
    SingerSubprocessAdapter,
    SingerUnavailableError,
    TsinferTsdateAdapter,
    get_adapter,
    run_adapter_cli,
)
from .bundle import (
    ArrgBundle,
    EpochInfo,
    LIBRARY_EVIDENCE_SCHEMA,
    PARQUET_TABLE_FILES,
    TABLE_SCHEMAS,
    ValidationReport,
    open_epoch,
)
from .runner import ArrgCli, ArrgCliError, ArrgCommandResult

__all__ = [
    "ArrgBundle",
    "ArrgCli",
    "ArrgCliError",
    "ArrgCommandResult",
    "BlockTreeAdapterConfig",
    "EpochInfo",
    "LIBRARY_EVIDENCE_SCHEMA",
    "PARQUET_TABLE_FILES",
    "SingerSubprocessAdapter",
    "SingerUnavailableError",
    "TABLE_SCHEMAS",
    "TsinferTsdateAdapter",
    "ValidationReport",
    "get_adapter",
    "open_epoch",
    "run_adapter_cli",
]
