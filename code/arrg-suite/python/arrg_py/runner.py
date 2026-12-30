"""Typed Python subprocess wrapper around the compiled `arrg` CLI binary."""

from __future__ import annotations

from dataclasses import dataclass
import json
import os
from pathlib import Path
import shutil
import subprocess
from typing import Any, Mapping, Sequence


class ArrgCliError(RuntimeError):
    """Raised when an `arrg` CLI invocation fails with a non-zero exit code."""

    def __init__(
        self,
        command: list[str],
        returncode: int,
        stdout: str,
        stderr: str,
    ) -> None:
        self.command = command
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr
        detail = stderr.strip() or stdout.strip() or f"exit code {returncode}"
        super().__init__(f"Command {' '.join(command)} failed ({returncode}): {detail}")


@dataclass(frozen=True)
class ArrgCommandResult:
    """Captured result of an `arrg` CLI invocation."""

    command: list[str]
    returncode: int
    stdout: str
    stderr: str

    def json(self) -> Any:
        return json.loads(self.stdout)


def _is_executable(path: Path) -> bool:
    return path.is_file() and os.access(path, os.X_OK)


class ArrgCli:
    """Subprocess wrapper discovering `arrg` (`target/release`, `target/debug`, or `PATH`)."""

    def __init__(
        self,
        binary_path: str | Path | None = None,
        *,
        search_root: str | Path | None = None,
        env: Mapping[str, str] | None = None,
        timeout: float | None = None,
    ) -> None:
        self.binary_path = self.find_binary(
            binary_path=binary_path, search_root=search_root
        )
        self.env = dict(env) if env is not None else None
        self.timeout = timeout

    @staticmethod
    def find_binary(
        binary_path: str | Path | None = None,
        *,
        search_root: str | Path | None = None,
    ) -> Path:
        """Discover the compiled `arrg` binary.

        Resolution order:
        1. Explicit `binary_path` argument
        2. `ARRG_BIN` environment variable
        3. `target/release/arrg` then `target/debug/arrg` walking upward from `search_root` or this file
        4. `arrg` on `PATH`
        """
        if binary_path is not None:
            p = Path(binary_path).expanduser().resolve()
            if _is_executable(p):
                return p
            raise FileNotFoundError(f"Specified arrg binary is not executable: {p}")

        env_bin = os.environ.get("ARRG_BIN")
        if env_bin:
            p = Path(env_bin).expanduser().resolve()
            if _is_executable(p):
                return p
            raise FileNotFoundError(f"ARRG_BIN does not point to an executable file: {p}")

        start_dir = (
            Path(search_root).expanduser().resolve()
            if search_root is not None
            else Path(__file__).resolve().parent
        )
        for parent in (start_dir, *start_dir.parents):
            for profile in ("release", "debug"):
                candidate = parent / "target" / profile / "arrg"
                if _is_executable(candidate):
                    return candidate

        which_bin = shutil.which("arrg")
        if which_bin:
            return Path(which_bin).resolve()

        raise FileNotFoundError(
            "Could not find compiled 'arrg' binary in target/release/arrg, target/debug/arrg, ARRG_BIN, or PATH"
        )

    def run(
        self,
        args: Sequence[str],
        *,
        cwd: str | Path | None = None,
        check: bool = True,
        timeout: float | None = None,
    ) -> ArrgCommandResult:
        """Execute `arrg <args...>` and return captured output."""
        cmd = [str(self.binary_path), *[str(a) for a in args]]
        merged_env = None
        if self.env is not None:
            merged_env = os.environ.copy()
            merged_env.update(self.env)

        proc = subprocess.run(
            cmd,
            cwd=str(cwd) if cwd is not None else None,
            env=merged_env,
            capture_output=True,
            text=True,
            timeout=timeout if timeout is not None else self.timeout,
            check=False,
        )
        result = ArrgCommandResult(
            command=cmd,
            returncode=proc.returncode,
            stdout=proc.stdout,
            stderr=proc.stderr,
        )
        if check and proc.returncode != 0:
            raise ArrgCliError(cmd, proc.returncode, proc.stdout, proc.stderr)
        return result

    def init(
        self,
        workspace: str | Path,
        *,
        force: bool = False,
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = ["init", "--workspace", str(workspace)]
        if force:
            args.append("--force")
        args.extend(extra_args)
        return self.run(args)

    def register(
        self,
        workspace: str | Path,
        *,
        manifest: str | Path | None = None,
        pedigree: str | Path | None = None,
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = ["register", "--workspace", str(workspace)]
        if manifest is not None:
            args.extend(["--manifest", str(manifest)])
        if pedigree is not None:
            args.extend(["--pedigree", str(pedigree)])
        args.extend(extra_args)
        return self.run(args)

    def build_catalog(
        self,
        workspace: str | Path,
        *,
        k: int = 31,
        repeat_fasta: str | Path | None = None,
        threads: int | None = None,
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = ["build-catalog", "--workspace", str(workspace), "--k", str(k)]
        if repeat_fasta is not None:
            args.extend(["--repeat-fasta", str(repeat_fasta)])
        if threads is not None:
            args.extend(["--threads", str(threads)])
        args.extend(extra_args)
        return self.run(args)

    def ingest(
        self,
        workspace: str | Path,
        *,
        library_id: str | None = None,
        reads: Sequence[str | Path] = (),
        vcf: str | Path | None = None,
        bed: str | Path | None = None,
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = ["ingest", "--workspace", str(workspace)]
        if library_id is not None:
            args.extend(["--library-id", library_id])
        for r in reads:
            args.extend(["--reads", str(r)])
        if vcf is not None:
            args.extend(["--vcf", str(vcf)])
        if bed is not None:
            args.extend(["--bed", str(bed)])
        args.extend(extra_args)
        return self.run(args)

    def polarize(
        self,
        workspace: str | Path,
        *,
        outgroups: Sequence[str | Path] = (),
        model: str = "hky85",
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = ["polarize", "--workspace", str(workspace), "--model", model]
        for og in outgroups:
            args.extend(["--outgroup", str(og)])
        args.extend(extra_args)
        return self.run(args)

    def epoch(
        self,
        workspace: str | Path,
        *,
        engine: str = "native",
        mcmc_samples: int | None = None,
        seed: int | None = None,
        incremental: bool = True,
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = ["epoch", "--workspace", str(workspace), "--engine", engine]
        if mcmc_samples is not None:
            args.extend(["--mcmc-samples", str(mcmc_samples)])
        if seed is not None:
            args.extend(["--seed", str(seed)])
        if not incremental:
            args.append("--clean-rebuild")
        args.extend(extra_args)
        return self.run(args)

    def liftover(
        self,
        workspace: str | Path,
        *,
        source_epoch: str | None = None,
        target_epoch: str | None = None,
        input_path: str | Path | None = None,
        output_path: str | Path | None = None,
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = ["liftover", "--workspace", str(workspace)]
        if source_epoch is not None:
            args.extend(["--from-epoch", source_epoch])
        if target_epoch is not None:
            args.extend(["--to-epoch", target_epoch])
        if input_path is not None:
            args.extend(["--input", str(input_path)])
        if output_path is not None:
            args.extend(["--output", str(output_path)])
        args.extend(extra_args)
        return self.run(args)

    def design(
        self,
        workspace: str | Path,
        *,
        budget: int | None = None,
        output_path: str | Path | None = None,
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = ["design", "--workspace", str(workspace)]
        if budget is not None:
            args.extend(["--budget", str(budget)])
        if output_path is not None:
            args.extend(["--output", str(output_path)])
        args.extend(extra_args)
        return self.run(args)

    def export_vcf(
        self,
        workspace: str | Path,
        output: str | Path,
        *,
        prior_family: str = "arrg_ls",
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = [
            "export",
            "vcf",
            "--workspace",
            str(workspace),
            "--output",
            str(output),
            "--prior-family",
            prior_family,
        ]
        args.extend(extra_args)
        return self.run(args)

    def export_gfa(
        self,
        workspace: str | Path,
        output: str | Path,
        *,
        version: int = 1,
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = [
            "export",
            "gfa",
            "--workspace",
            str(workspace),
            "--output",
            str(output),
            "--version",
            str(version),
        ]
        args.extend(extra_args)
        return self.run(args)

    def export_gwas(
        self,
        workspace: str | Path,
        output_prefix: str | Path,
        *,
        prior_family: str = "arrg_ls",
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = [
            "export",
            "gwas",
            "--workspace",
            str(workspace),
            "--output-prefix",
            str(output_prefix),
            "--prior-family",
            prior_family,
        ]
        args.extend(extra_args)
        return self.run(args)

    def validate(
        self,
        workspace: str | Path,
        *,
        strict: bool = True,
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = ["validate", "--workspace", str(workspace)]
        if strict:
            args.append("--strict")
        args.extend(extra_args)
        return self.run(args)

    def status(
        self,
        workspace: str | Path,
        *,
        json_output: bool = False,
        extra_args: Sequence[str] = (),
    ) -> ArrgCommandResult:
        args = ["status", "--workspace", str(workspace)]
        if json_output:
            args.append("--json")
        args.extend(extra_args)
        return self.run(args)
