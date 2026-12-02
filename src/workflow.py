"""Prepare patent-level inputs, estimate the R models, and render the figures."""

from collections import deque
from csv import DictReader
from dataclasses import asdict, dataclass
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from typing import ClassVar

from . import FIRST_GRANT_YEAR, LAST_GRANT_YEAR


MODEL_INPUTS = (
    "main", "prefiling", "larger_team_cap", "technology_5y", "cpc_at_issue", "current_on_issue_sample",
)
MODEL_TABLES = ("coefficients.csv", "model_stats.csv")
REQUIRED_PLOT_FILES = ("model_inputs/main.csv", "tables/coefficients.csv", "tables/model_stats.csv")
MODEL_BATCH_ROWS = 250_000


@dataclass(frozen=True)
class Settings:
    project_root: Path
    data_root: Path
    run_name: str = "grant_1976_2025"
    max_source_team: int = 15
    larger_team_cap: int | None = 25
    at_issue_cpc: Path | None = None
    at_issue_first_year: int = 2013
    rscript: str = "Rscript"
    r_threads: int = 8
    figure_min_arm: int = 10
    plot_backend: str = "auto"
    data_threads: int = 4

    first_focal_year: ClassVar[int] = FIRST_GRANT_YEAR
    last_year: ClassVar[int] = LAST_GRANT_YEAR

    def __post_init__(self):
        if not re.fullmatch(r"[A-Za-z0-9_-]+", self.run_name):
            raise ValueError("run_name may contain letters, digits, underscores, and hyphens.")
        if self.max_source_team < 3 or (
            self.larger_team_cap is not None and self.larger_team_cap <= self.max_source_team
        ):
            raise ValueError("Provide a team cap of at least 3 and a larger sensitivity cap.")
        if self.r_threads < 1 or self.data_threads < 1 or self.figure_min_arm < 1:
            raise ValueError("r_threads, data_threads, and figure_min_arm must be positive.")
        if self.plot_backend not in {"auto", "r"}:
            raise ValueError("The figure plates are rendered with R. Set plot_backend to 'auto' or 'r'.")

    @property
    def output(self):
        return Path(self.project_root).resolve() / "results" / self.run_name

    @property
    def inputs(self):
        return self.output / "model_inputs"

    @property
    def tables(self):
        return self.output / "tables"

    @property
    def figures(self):
        return self.output / "figures"


def _model_input_batches(exposure, novelty, details, current):
    import numpy as np
    import pandas as pd
    import pyarrow as pa

    if exposure["patent_id"].duplicated().any():
        raise ValueError("Model input exposure must have one row per patent.")
    for start in range(0, max(1, len(exposure)), MODEL_BATCH_ROWS):
        block = exposure.iloc[start:start + MODEL_BATCH_ROWS]
        ids = block["patent_id"]
        novelty_rows = novelty.index.get_indexer(ids)
        detail_rows = details.index.get_indexer(ids)
        matched = (novelty_rows >= 0) & (detail_rows >= 0)
        if not matched.all():
            block = block.iloc[np.flatnonzero(matched)]
        technology = novelty.take(novelty_rows[matched]).reset_index(drop=True)
        if current is not None:
            outcomes = current.reindex(block["patent_id"])
            for name in outcomes:
                technology[name] = outcomes[name].array
        frame = pd.concat([
            block.reset_index(drop=True), technology,
            details.take(detail_rows[matched]).reset_index(drop=True),
        ], axis=1)
        yield pa.Table.from_pandas(frame, preserve_index=False, nthreads=1)


def _write_model_input(path, exposure, novelty, details, current=None):
    from pyarrow.csv import CSVWriter

    batches = _model_input_batches(exposure, novelty, details, current)
    first = next(batches)
    with path.open("wb") as sink, CSVWriter(sink, first.schema) as writer:
        writer.write_table(first)
        for block in batches:
            writer.write_table(block)


def _by_patent(data):
    indexed = data.set_index("patent_id")
    if not indexed.index.is_unique:
        raise ValueError("Model data must have one row per patent.")
    return indexed


def _issue_comparison(cfg, destination, patents, network, technology, details):
    from .source_data import iter_cpc
    from .technology import build_technology

    issue_ids = patents.loc[patents["grant_year"].ge(cfg.at_issue_first_year), "patent_id"]
    assignments = iter_cpc(Path(cfg.at_issue_cpc).expanduser(), issue_ids)
    issue = _by_patent(build_technology(patents, assignments, 10, max_source_codes=None))
    outcomes = ["new_cpc_pair_share", "any_new_cpc_pair"]
    observed = technology.loc[technology["new_cpc_pair_share"].notna(), outcomes]
    issue = issue.loc[issue["new_cpc_pair_share"].notna() & issue.index.isin(observed.index)]
    if issue.empty:
        return
    _write_model_input(destination / "cpc_at_issue.csv", network, issue, details)
    _write_model_input(destination / "current_on_issue_sample.csv", network, issue, details, observed)


def _build_inputs(cfg, destination):
    import pandas as pd

    from .network import build_network_variants
    from .source_data import iter_cpc, load_claims, load_inventors, load_patents
    from .technology import build_technology_windows

    root = Path(cfg.data_root).expanduser()
    core = root / "02_core"
    print("Reading utility grants and dates", flush=True)
    patents = load_patents(core / "patent_dates.parquet", core / "patent.parquet")
    print("Reading inventor assignments", flush=True)
    inventors = load_inventors(core / "patent_inventor.parquet", patents["patent_id"])
    print("Building inventor histories and sensitivity variants", flush=True)
    exposures = build_network_variants(patents, inventors, (3, 5, 10), cfg.max_source_team, cfg.larger_team_cap)
    del inventors
    network = exposures["main"]
    focal = patents["patent_id"].isin(network["patent_id"])

    details = _by_patent(patents.loc[focal, ["patent_id", "grant_year"]])
    claims_path = root / "patent_metric_panel.parquet"
    if claims_path.is_file():
        claims = _by_patent(load_claims(claims_path, pd.Series(details.index)))
        details["num_claims"] = claims["num_claims"].reindex(details.index)
        del claims
    else:
        details["num_claims"] = pd.array([pd.NA], dtype="Int64").repeat(len(details))
    patents["is_focal"] = focal

    cpc_path = core / "patent_cpc.parquet"
    staged_cpc = root / "01_stage_parquet" / "cpc_current.parquet"
    if not cpc_path.is_file() and staged_cpc.is_file():
        cpc_path = staged_cpc
    print("Building rolling CPC pair histories and novelty outcomes", flush=True)
    assignments = iter_cpc(cpc_path, patents["patent_id"])
    novelty = build_technology_windows(patents, assignments, (10, 5), max_source_codes=None)
    technology = _by_patent(novelty[10])
    shorter = _by_patent(novelty[5])
    del novelty

    print("Writing model inputs", flush=True)
    for name in tuple(exposures):
        exposure = exposures.pop(name)
        _write_model_input(destination / f"{name}.csv", exposure, technology, details)
        del exposure
    _write_model_input(destination / "technology_5y.csv", network, shorter, details)
    del shorter

    if cfg.at_issue_cpc is not None:
        print("Computing at-issue CPC comparison", flush=True)
        _issue_comparison(cfg, destination, patents, network, technology, details)


class WorkerExitError(RuntimeError):
    def __init__(self, phase, status, detail):
        self.status = status
        status_text = f"{status} (0x{status & 0xFFFFFFFF:08X})" if os.name == "nt" else str(status)
        super().__init__(f"{phase} worker exited with status {status_text}.\n{detail}")


def _stream_process(command, phase, *, env=None):
    tail = deque(maxlen=30)
    with subprocess.Popen(
        command, cwd=Path(__file__).resolve().parents[1], stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, env=env, text=True, encoding="utf-8", errors="replace",
    ) as process:
        try:
            for line in process.stdout:
                tail.append(line)
                print(line, end="", flush=True)
            status = process.wait()
        except BaseException:
            if process.poll() is None:
                process.kill()
            raise
    if status != 0:
        raise WorkerExitError(phase, status, "".join(tail).rstrip())


def _run_prepare(cfg, target):
    settings = asdict(cfg)
    settings["project_root"] = str(Path(cfg.project_root).resolve())
    settings["data_root"] = str(Path(cfg.data_root).expanduser().resolve())
    if cfg.at_issue_cpc is not None:
        settings["at_issue_cpc"] = str(Path(cfg.at_issue_cpc).expanduser().resolve())
    command = [
        sys.executable, "-u", "-X", "faulthandler", "-m", "src.workflow",
        json.dumps(settings, ensure_ascii=True, default=str), str(target),
    ]
    env = os.environ | {
        "PYTHONIOENCODING": "utf-8", "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
    }
    _stream_process(command, "prepare", env=env)


def prepare(cfg):
    """Write model inputs from the 1976–2025 U.S. Utility grant population."""
    for folder in (cfg.inputs, cfg.tables, cfg.figures):
        folder.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=cfg.output) as directory:
        staged = Path(directory)
        _run_prepare(cfg, staged)
        if not (staged / "main.csv").is_file():
            raise RuntimeError("Preparation completed without writing main.csv.")
        for name in MODEL_INPUTS:
            filename = f"{name}.csv"
            destination = cfg.inputs / filename
            if (staged / filename).is_file():
                (staged / filename).replace(destination)
            else:
                destination.unlink(missing_ok=True)
    for name in MODEL_TABLES:
        (cfg.tables / name).unlink(missing_ok=True)
    return cfg.inputs / "main.csv"


def _find_rscript(cfg):
    rscript = shutil.which(cfg.rscript)
    if rscript is None:
        raise FileNotFoundError("Rscript not found. Set rscript to its full path in Settings.")
    return str(Path(rscript).resolve())


def fit(cfg, *, return_frame=True):
    """Estimate the fixed-effect models and return the model summary."""
    if not (cfg.inputs / "main.csv").is_file():
        raise FileNotFoundError("Run prepare before fitting the models.")
    script = Path(__file__).resolve().parent / "models.R"
    cfg.tables.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=cfg.tables) as directory:
        staged = Path(directory)
        command = [_find_rscript(cfg), str(script), str(cfg.inputs), str(staged), str(cfg.r_threads)]
        _stream_process(command, "fixest")
        if not all((staged / name).is_file() for name in MODEL_TABLES):
            raise RuntimeError("fixest did not write both model tables.")
        for name in MODEL_TABLES:
            (staged / name).replace(cfg.tables / name)
    path = cfg.tables / "model_stats.csv"
    if return_frame:
        import pandas as pd

        return pd.read_csv(path)
    return path


def plot(cfg):
    """Render the research figures and their source tables with R."""
    if not all((cfg.output / name).is_file() for name in REQUIRED_PLOT_FILES):
        raise FileNotFoundError(f"Missing model inputs or estimates in {cfg.output}.")
    figure_destination = cfg.figures / "atlas"
    data_destination = cfg.tables / "figure_data" / "atlas"
    with TemporaryDirectory(dir=cfg.output) as directory:
        stage = Path(directory)
        command = [
            _find_rscript(cfg), "src/render_figures.R", str(cfg.inputs), str(cfg.tables), str(stage),
            str(cfg.figure_min_arm), str(cfg.r_threads), str(cfg.first_focal_year), str(cfg.last_year),
        ]
        _stream_process(command, "R plot")
        figures = stage / "figures"
        names = (stage / "plots.txt").read_text(encoding="utf-8").splitlines()
        if not names or any(Path(name).name != name or not (figures / name).is_file() for name in names):
            raise RuntimeError("The R plot worker did not return the expected figure files.")
        paths = [figure_destination / name for name in names]
        for source, destination in ((figures, figure_destination),
                                    (stage / "figure_data", data_destination)):
            destination.mkdir(parents=True, exist_ok=True)
            for path in source.iterdir():
                path.replace(destination / path.name)
        return paths


def latest_completed_run(project_root):
    """Find the most recently estimated run with a successful B2 model."""
    results = Path(project_root) / "results"
    candidates = [
        folder for folder in results.glob("*")
        if folder.is_dir() and re.fullmatch(r"[A-Za-z0-9_-]+", folder.name)
        and not (folder / "SYNTHETIC_LAYOUT_DEMO.txt").is_file()
        and all((folder / name).is_file() for name in REQUIRED_PLOT_FILES)
    ]
    candidates.sort(key=lambda folder: (folder / "tables" / "coefficients.csv").stat().st_mtime_ns,
                    reverse=True)
    for folder in candidates:
        with (folder / "tables" / "model_stats.csv").open(encoding="utf-8-sig", newline="") as stream:
            if any(row.get("model") == "B2" and row.get("status") == "ok" for row in DictReader(stream)):
                return folder.name
    raise FileNotFoundError(f"No completed B2 run found in {results}.")


def _worker(settings, target):
    import pandas as pd
    import pyarrow as pa

    pd.set_option("compute.use_numexpr", False)
    cfg = Settings(**json.loads(settings))
    pa.set_cpu_count(cfg.data_threads)
    pa.set_io_thread_count(cfg.data_threads)
    _build_inputs(cfg, Path(target))


if __name__ == "__main__":
    _worker(*sys.argv[1:])
