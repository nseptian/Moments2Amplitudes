"""
Lightweight terminal UI helpers built on ``rich`` (with clean plain-text fallback).

Works seamlessly over SSH / batch terminals with zero browser or X11 requirements.
"""

from __future__ import annotations

import sys
import threading
import time
from contextlib import contextmanager
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

try:
    from rich.console import Console
    from rich.panel import Panel
    from rich.progress import (
        BarColumn,
        MofNCompleteColumn,
        Progress,
        ProgressColumn,
        SpinnerColumn,
        TextColumn,
        TimeElapsedColumn,
        TimeRemainingColumn,
    )
    from rich.table import Column, Table
    from rich.text import Text
    from rich.tree import Tree
    from rich import box

    HAS_RICH = True
except ImportError:
    Console = None  # type: ignore[assignment]
    Panel = None  # type: ignore[assignment]
    Progress = None  # type: ignore[assignment]
    ProgressColumn = object  # type: ignore[assignment,misc]
    Table = None  # type: ignore[assignment]
    Text = None  # type: ignore[assignment]
    Tree = None  # type: ignore[assignment]
    box = None  # type: ignore[assignment]
    HAS_RICH = False

_CONSOLE = Console() if HAS_RICH else None


def is_rich_available() -> bool:
    """Return True if ``rich`` is installed and importable."""
    return HAS_RICH


def get_console():
    """Return the shared Rich Console instance, or None if unavailable."""
    return _CONSOLE


def print_header(title: str, subtitle: Optional[str] = None, style: str = "blue") -> None:
    """Render a compact, high-contrast section header panel (or plain ASCII banner)."""
    if HAS_RICH and _CONSOLE is not None:
        from rich.console import Group
        from rich.rule import Rule

        renderables: List[object] = [Text(title, style="bold")]
        if subtitle:
            renderables.append(Rule(style=style))
            lines = subtitle.splitlines()
            has_kv = any(":" in ln and not ln.startswith(" ") for ln in lines)
            if has_kv:
                grid = Table.grid(padding=(0, 1))
                grid.add_column(style="bold cyan", no_wrap=True)
                grid.add_column(style=style, no_wrap=True)
                grid.add_column(overflow="fold")
                for ln in lines:
                    if not ln.startswith(" ") and ":" in ln:
                        key, val = ln.split(":", 1)
                        val = val.strip()
                        if val:
                            grid.add_row(key.strip(), "│", Text(val))
                        else:
                            grid.add_row(key.strip(), "│", Text(""))
                    else:
                        grid.add_row("", "│", Text(ln.strip()))
                renderables.append(grid)
            else:
                renderables.append(Text(subtitle))
        _CONSOLE.print(Panel(Group(*renderables), border_style=style, box=box.ROUNDED, expand=False))
    else:
        print(f"\n=== {title} ===")
        if subtitle:
            print("-" * max(len(title) + 8, 40))
            print(subtitle)


def print_table(
    title: str,
    columns: Sequence[str],
    rows: Iterable[Sequence[object]],
    col_styles: Optional[Sequence[str]] = None,
    justify: Optional[Sequence[str]] = None,
) -> None:
    """Render a rounded Rich table (or aligned plain-text table if rich is missing)."""
    row_list = [list(r) for r in rows]
    if HAS_RICH and _CONSOLE is not None:
        table = Table(title=title, box=box.ROUNDED, header_style="bold cyan")
        for idx, col in enumerate(columns):
            style = col_styles[idx] if col_styles and idx < len(col_styles) else None
            just = justify[idx] if justify and idx < len(justify) else "left"
            table.add_column(str(col), style=style, justify=just)
        for row in row_list:
            table.add_row(*[str(cell) for cell in row])
        _CONSOLE.print(table)
    else:
        print(f"\n{title}")
        widths = [
            max([len(str(col))] + [len(str(r[i])) for r in row_list if i < len(r)])
            for i, col in enumerate(columns)
        ]
        header = " | ".join(str(col).ljust(widths[i]) for i, col in enumerate(columns))
        print(header)
        print("-" * len(header))
        for row in row_list:
            print(" | ".join(str(row[i]).ljust(widths[i]) for i in range(len(columns))))


def render_validation_tree(
    config_path: str,
    ok: bool,
    metadata: Sequence[Tuple[str, str]],
    waves: Sequence[Tuple[str, str]] = (),
    tbins: Sequence[Tuple[str, str]] = (),
    errors: Sequence[str] = (),
) -> None:
    """Display a structured configuration validation tree using Rich (or plain text)."""
    if HAS_RICH and _CONSOLE is not None:
        badge = "[bold green]VALID[/bold green]" if ok else "[bold red]INVALID[/bold red]"
        root = Tree(f"{badge}  [bold]{config_path}[/bold]")
        for key, val in metadata:
            root.add(f"[cyan]{key}:[/cyan] {val}")
        if tbins:
            tb_node = root.add(f"[cyan]t-bins ({len(tbins)})[/cyan]")
            for name, path in tbins:
                tb_node.add(f"[bold]{name}[/bold]  [dim]{path}[/dim]")
        if waves:
            w_node = root.add(f"[cyan]Waves ({len(waves)})[/cyan]")
            for label, desc in waves:
                w_node.add(f"[bold]{label}[/bold]: {desc}")
        if errors:
            err_node = root.add("[bold red]Errors[/bold red]")
            for err in errors:
                err_node.add(f"[red]{err}[/red]")
        _CONSOLE.print(root)
    else:
        status = "[OK] Configuration is valid!" if ok else "[VALIDATION FAILED] Found issues:"
        print(f"\n{status} ({config_path})")
        for key, val in metadata:
            print(f"  {key}: {val}")
        if tbins:
            print(f"  t-Bins ({len(tbins)}):")
            for name, path in tbins:
                print(f"    * {name}: {path}")
        if waves:
            print(f"  Waves ({len(waves)}):")
            for label, desc in waves:
                print(f"    * {label}: {desc}")
        for err in errors:
            print(f"  - {err}")


@contextmanager
def create_progress_bar(
    description: str,
    total: int,
    *,
    force_plain: bool = False,
) -> Iterator[Tuple[Optional[object], Optional[object]]]:
    """
    Yield ``(progress, task_id)`` for a live Rich progress bar on TTY terminals,
    or ``(None, None)`` in non-TTY / batch logs or when ``rich`` is unavailable.
    """
    use_rich = HAS_RICH and (not force_plain) and sys.stdout.isatty() and total > 0
    if not use_rich:
        yield (None, None)
        return

    progress = Progress(
        SpinnerColumn(),
        TextColumn("[bold cyan]{task.description}"),
        BarColumn(),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
        TextColumn("ETA"),
        TimeRemainingColumn(),
        TextColumn("{task.fields[info]}"),
        console=_CONSOLE,
        transient=False,
    )
    with progress:
        task_id = progress.add_task(description, total=total, info="")
        yield (progress, task_id)


class _OutcomeBarColumn(ProgressColumn):
    """Custom progress bar showing colored outcome segments and blinking running dots."""

    def __init__(
        self,
        stats_map: Dict[str, Dict[str, float]],
        stopping_map: Dict[str, bool],
        stopped_map: Dict[str, bool],
        bar_width: int = 28,
    ) -> None:
        super().__init__()
        self._stats_map = stats_map
        self._stopping_map = stopping_map
        self._stopped_map = stopped_map
        self.bar_width = max(8, int(bar_width))

    def render(self, task) -> "Text":
        tbin = task.description
        total = max(1, int(task.total or 1))
        st = self._stats_map.get(tbin, {})
        ok = int(st.get("ok", 0))
        limit = int(st.get("limit", 0))
        fail = int(st.get("fail", 0))
        cached = int(st.get("cached", 0))
        running = int(st.get("running", 0))
        done = ok + limit + fail + cached
        width = self.bar_width

        def _alloc(count: int) -> int:
            if count <= 0:
                return 0
            return max(1, round(count * width / total))

        n_ok = _alloc(ok)
        n_lim = _alloc(limit)
        n_fail = _alloc(fail)
        n_cached = _alloc(cached)
        n_run = _alloc(running) if running > 0 else 0

        # Clamp allocated cells to bar width while preserving visibility of finished/running groups
        total_alloc = n_ok + n_lim + n_fail + n_cached + n_run
        while total_alloc > width:
            for attr_name in ("cached", "ok", "lim", "fail", "run"):
                if total_alloc <= width:
                    break
                if attr_name == "ok" and n_ok > 1:
                    n_ok -= 1
                    total_alloc -= 1
                elif attr_name == "lim" and n_lim > 1:
                    n_lim -= 1
                    total_alloc -= 1
                elif attr_name == "fail" and n_fail > 1:
                    n_fail -= 1
                    total_alloc -= 1
                elif attr_name == "cached" and n_cached > 1:
                    n_cached -= 1
                    total_alloc -= 1
                elif attr_name == "run" and n_run > 1:
                    n_run -= 1
                    total_alloc -= 1
            else:
                if total_alloc > width:
                    if n_run > 0:
                        n_run -= 1
                    elif n_cached > 0:
                        n_cached -= 1
                    elif n_ok > 0:
                        n_ok -= 1
                    elif n_lim > 0:
                        n_lim -= 1
                    elif n_fail > 0:
                        n_fail -= 1
                    total_alloc -= 1

        # If all fits are finished, fill remaining rounding gap with the dominant finished category
        if done >= total and running == 0 and total_alloc < width:
            gap = width - total_alloc
            if ok >= limit and ok >= fail and ok >= cached:
                n_ok += gap
            elif limit >= fail and limit >= cached:
                n_lim += gap
            elif fail >= cached:
                n_fail += gap
            else:
                n_cached += gap
            total_alloc = width

        n_rem = max(0, width - total_alloc)
        blink_on = (int(time.monotonic() * 2.5) % 2) == 0
        is_stopping = self._stopping_map.get(tbin, False)
        is_stopped = self._stopped_map.get(tbin, False)

        bar = Text()
        if n_ok:
            bar.append("█" * n_ok, style="bold green")
        if n_lim:
            bar.append("█" * n_lim, style="bold yellow")
        if n_fail:
            bar.append("█" * n_fail, style="bold red")
        if n_cached:
            bar.append("█" * n_cached, style="magenta")
        if n_run:
            if is_stopping:
                run_char = "█" if blink_on else "░"
                run_style = "bold yellow" if blink_on else "dim yellow"
            else:
                run_char = "█" if blink_on else "░"
                run_style = "bold bright_cyan" if blink_on else "dim cyan"
            bar.append(run_char * n_run, style=run_style)
        if n_rem:
            rem_char = "░" if not is_stopped else "·"
            bar.append(rem_char * n_rem, style="grey37")
        return bar


class MultiTBinProgress:
    """
    Thread-safe Rich multi-row progress display: one progress bar row per t-bin,
    with color-coded counts for each finished fit outcome:
      - green   ✓ : converged (valid, status=0, not at limit)
      - yellow  ⚠ : hit parameter limit
      - red     ✗ : failed
      - magenta ◆ : cached/skipped
    """

    def __init__(self, tbins: Sequence[str], total_per_tbin: int, *, force_plain: bool = False):
        self.tbins = list(tbins)
        self.total_per_tbin = max(1, int(total_per_tbin))
        self.enabled = (
            HAS_RICH
            and (not force_plain)
            and sys.stdout.isatty()
            and len(self.tbins) > 0
        )
        self._lock = threading.Lock()
        self._progress: Optional[object] = None
        self._tasks: Dict[str, object] = {}
        self._stopping: Dict[str, bool] = {t: False for t in self.tbins}
        self._stopped: Dict[str, bool] = {t: False for t in self.tbins}
        self._stats: Dict[str, Dict[str, float]] = {
            t: {"ok": 0, "limit": 0, "fail": 0, "cached": 0, "running": 0, "best_chi2": float("inf")}
            for t in self.tbins
        }

    def __enter__(self) -> "MultiTBinProgress":
        if self.enabled:
            self._progress = Progress(
                SpinnerColumn(),
                TextColumn("[bold]{task.description:<8}"),
                _OutcomeBarColumn(self._stats, self._stopping, self._stopped, bar_width=28),
                MofNCompleteColumn(),
                TimeElapsedColumn(),
                TextColumn("ETA"),
                TimeRemainingColumn(),
                TextColumn("{task.fields[info]}"),
                console=_CONSOLE,
                transient=False,
                refresh_per_second=5,
            )
            self._progress.__enter__()
            for t in self.tbins:
                self._tasks[t] = self._progress.add_task(
                    t,
                    total=self.total_per_tbin,
                    info="[dim]waiting...[/dim]",
                )
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        if self._progress is not None:
            self._progress.__exit__(exc_type, exc, tb)
            self._progress = None

    def _format_info(self, st: Dict[str, float], tbin: Optional[str] = None) -> str:
        best_s = f"{st['best_chi2']:.2f}" if st["best_chi2"] < float("inf") else "-"
        parts = []
        if tbin is not None and self._stopped.get(tbin):
            parts.append("[bold red]■ stopped[/bold red]")
        elif tbin is not None and self._stopping.get(tbin):
            parts.append("[bold yellow]⏹ stopping...[/bold yellow]")
        elif st["running"] > 0:
            parts.append(f"[bright_cyan]▶ {int(st['running'])}[/bright_cyan]")
        parts.extend([
            f"[bold green]✓ {int(st['ok'])}[/bold green]",
            f"[bold yellow]⚠ {int(st['limit'])}[/bold yellow]",
            f"[bold red]✗ {int(st['fail'])}[/bold red]",
        ])
        if st["cached"] > 0:
            parts.append(f"[magenta]◆ {int(st['cached'])}[/magenta]")
        parts.append(f"best χ²=[bold]{best_s}[/bold]")
        return "  ".join(parts)

    def mark_seed_started(self, tbin: str) -> None:
        if not self.enabled or self._progress is None:
            return
        with self._lock:
            task_id = self._tasks.get(tbin)
            if task_id is None:
                return
            st = self._stats[tbin]
            st["running"] += 1
            self._progress.update(
                task_id,
                info=self._format_info(st, tbin),
            )

    def mark_stopping(self, tbin: Optional[str] = None) -> None:
        if not self.enabled or self._progress is None:
            return
        with self._lock:
            targets = [tbin] if tbin is not None else self.tbins
            for t in targets:
                task_id = self._tasks.get(t)
                if task_id is None:
                    continue
                st = self._stats[t]
                if tbin is not None or st["running"] > 0:
                    self._stopping[t] = True
                    self._progress.update(task_id, info=self._format_info(st, t))

    def mark_stopped(self, tbin: Optional[str] = None) -> None:
        if not self.enabled or self._progress is None:
            return
        with self._lock:
            targets = [tbin] if tbin is not None else self.tbins
            for t in targets:
                task_id = self._tasks.get(t)
                if task_id is None:
                    continue
                st = self._stats[t]
                if self._stopping.get(t) or st["running"] > 0:
                    st["running"] = 0
                    self._stopping[t] = False
                    self._stopped[t] = True
                    self._progress.update(task_id, info=self._format_info(st, t))

    def record_seed(
        self,
        tbin: str,
        *,
        outcome: str,  # "ok" | "limit" | "fail" | "cached"
        chi2: Optional[float] = None,
    ) -> None:
        if not self.enabled or self._progress is None:
            return
        with self._lock:
            task_id = self._tasks.get(tbin)
            if task_id is None:
                return
            st = self._stats[tbin]
            if outcome != "cached" and st["running"] > 0:
                st["running"] -= 1
            if outcome in ("ok", "limit", "fail", "cached"):
                st[outcome] += 1
            if outcome == "ok" and chi2 is not None and chi2 < 1e8 and chi2 < st["best_chi2"]:
                st["best_chi2"] = chi2
            self._progress.update(
                task_id,
                advance=1,
                info=self._format_info(st, tbin),
            )

    def mark_error(self, tbin: str, message: str) -> None:
        if not self.enabled or self._progress is None:
            return
        with self._lock:
            task_id = self._tasks.get(tbin)
            if task_id is None:
                return
            self._progress.update(task_id, info=f"[bold red]ERROR: {message[:48]}[/bold red]")


def print_interrupt_status(message: str, *, style: str = "yellow") -> None:
    """Print a compact interrupt/shutdown status message."""
    if HAS_RICH and sys.stdout.isatty():
        _CONSOLE.print(f"[bold {style}]{message}[/bold {style}]")
    else:
        print(message, flush=True)


class GPUStageProgress:
    """Rich multi-stage progress bar for JAX GPU fits (falls back to flushed lines)."""

    def __init__(self, stages: Sequence[Tuple[str, int]]) -> None:
        self._stages = list(stages)
        self.enabled = bool(HAS_RICH and _CONSOLE is not None and sys.stdout.isatty())
        self._progress = None
        self._tasks: Dict[str, int] = {}

    def __enter__(self) -> "GPUStageProgress":
        self._saved_stderr_fd: Optional[int] = None
        if self.enabled:
            import os

            _CONSOLE.print()
            try:
                self._saved_stderr_fd = os.dup(2)
                devnull_fd = os.open(os.devnull, os.O_WRONLY)
                try:
                    os.dup2(devnull_fd, 2)
                finally:
                    os.close(devnull_fd)
            except OSError:
                if self._saved_stderr_fd is not None:
                    try:
                        os.close(self._saved_stderr_fd)
                    except OSError:
                        pass
                    self._saved_stderr_fd = None

            self._progress = Progress(
                SpinnerColumn(style="cyan"),
                TextColumn("[bold cyan]{task.description:<22}[/bold cyan]", table_column=Column(no_wrap=True)),
                BarColumn(bar_width=22, complete_style="green", finished_style="bold green"),
                MofNCompleteColumn(table_column=Column(justify="right", no_wrap=True)),
                TextColumn(
                    "{task.fields[info]:<22}",
                    table_column=Column(width=22, no_wrap=True, overflow="ellipsis"),
                ),
                TimeElapsedColumn(),
                TimeRemainingColumn(),
                console=_CONSOLE,
                refresh_per_second=4,
                transient=False,
                redirect_stdout=True,
                redirect_stderr=False,
            )
            self._progress.__enter__()
            for name, total in self._stages:
                self._tasks[name] = self._progress.add_task(name, total=max(1, int(total)), info="waiting")
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> None:
        if self._progress is not None:
            self._progress.__exit__(exc_type, exc_val, exc_tb)
            self._progress = None
        if getattr(self, "_saved_stderr_fd", None) is not None:
            import os

            try:
                os.dup2(self._saved_stderr_fd, 2)
                os.close(self._saved_stderr_fd)
            except OSError:
                pass
            self._saved_stderr_fd = None

    def update(self, name: str, *, advance: int = 0, completed: Optional[int] = None, info: str = "") -> None:
        if self.enabled and self._progress is not None and name in self._tasks:
            kwargs: Dict[str, object] = {"info": info}
            if completed is not None:
                kwargs["completed"] = completed
            elif advance:
                kwargs["advance"] = advance
            self._progress.update(self._tasks[name], **kwargs)
        else:
            print(f"  [{name}] {info}", flush=True)


def print_gpu_summary_table(
    title: str,
    *,
    total_chi2: float,
    moments_chi2: float,
    penalty: float,
    edm: float,
    min_eig: float,
    is_valid: bool,
    time_s: float,
    block_chi2: Dict[str, float],
    out_path: str,
) -> None:
    """Print a compact Rich summary table matching Minuit2 multi-start fit summaries."""
    status_tag = "[bold green]OK (VALID)[/bold green]" if is_valid else "[bold yellow]CHECK[/bold yellow]"
    if HAS_RICH and _CONSOLE is not None:
        tbl = Table(title=title, box=box.ROUNDED, show_header=True, header_style="bold cyan", expand=False)
        tbl.add_column("Metric / Block", style="bold", no_wrap=True)
        tbl.add_column("Value", justify="right", no_wrap=True)
        tbl.add_row("Status", status_tag)
        tbl.add_row("Total chi2", f"{total_chi2:.6f}")
        tbl.add_row("Moments chi2", f"{moments_chi2:.4f}")
        tbl.add_row("Prior penalty", f"{penalty:.4f}")
        tbl.add_row("EDM", f"{edm:.3e}")
        tbl.add_row("Hessian min_eig", f"{min_eig:.3e}")
        tbl.add_row("Wall time", f"{time_s:.2f} s")
        for label, val in block_chi2.items():
            tbl.add_row(f"  {label}", f"{val:.2f}")
        _CONSOLE.print(tbl)
        _CONSOLE.print(f"[bold cyan]Output ROOT:[/bold cyan] {out_path}")
    else:
        print(f"\n=== {title} ===")
        print(f"  status={'OK' if is_valid else 'CHECK'} | total={total_chi2:.6f} (mom={moments_chi2:.4f}, pen={penalty:.4f})")
        print(f"  EDM={edm:.3e} | min_eig={min_eig:.3e} | time={time_s:.2f}s")
        for label, val in block_chi2.items():
            print(f"  {label}: {val:.2f}")
        print(f"  OUT: {out_path}", flush=True)
