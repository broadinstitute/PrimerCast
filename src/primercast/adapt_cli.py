"""adapt - User-facing CLI for running the PrimerCast PCR primer design pipeline."""

import argparse
import csv
import io
import json
import os
import re
import shlex
import shutil
import smtplib
import subprocess
import sys
import time
import urllib.request
from datetime import datetime, timedelta
from email.message import EmailMessage
from importlib.resources import files
from pathlib import Path

from primercast.external import pathoplexus
from primercast.external.gget_virus import GGET_VIRUS
from primercast.utils.cpu import available_cores
from primercast.utils.diagnostics import explain_run, run_funnels, run_warnings
from primercast.utils.params import parse_params, parse_list_param


# Bundled as package data so it is found however the package is installed.
TEMPLATE_PATH = files("primercast.data").joinpath("Snakefile.template")


def _setup_run_dir(run_id: str, params_file: Path, targets: list[str]) -> Path:
    """Create run directory and copy inputs into it.

    Args:
        run_id: Run identifier (used as directory name).
        params_file: Path to the source params.txt.
        targets: List of all target names whose FASTA files should be copied.

    Returns:
        Path to the created run directory.
    """
    run_dir = Path(run_id)
    if run_dir.exists():
        print(f"Error: run directory '{run_dir}' already exists.", file=sys.stderr)
        sys.exit(1)

    run_dir.mkdir(parents=True)

    # Copy params.txt
    shutil.copy2(params_file, run_dir / "params.txt")

    # Copy target FASTA files
    target_seq_dir = run_dir / "target_seqs" / "original"
    target_seq_dir.mkdir(parents=True)

    source_dir = Path("target_seqs") / "original"
    if not source_dir.is_dir():
        print(f"Error: target_seqs/original/ directory not found.", file=sys.stderr)
        sys.exit(1)

    for name in targets:
        # Try common FASTA extensions
        found = False
        for ext in (".fa", ".fasta", ".fna"):
            src = source_dir / f"{name}{ext}"
            if src.exists():
                shutil.copy2(src, target_seq_dir / f"{name}{ext}")
                found = True
                break
        if not found:
            print(f"Warning: FASTA file for '{name}' not found in {source_dir}", file=sys.stderr)

    return run_dir


def _build_snakefile(
    targets: list[str],
    cross: list[str],
    host: list[str],
    panel: list[str],
    inner_run_id: str = "",
) -> str:
    """Read Snakefile.template and substitute header variable assignments."""
    template = TEMPLATE_PATH.read_text()

    def _list_literal(items: list[str]) -> str:
        return "[" + ", ".join(f"'{i}'" for i in items) + "]"

    replacements = {
        r"^TARGETS\s*=\s*\[.*?\]": f"TARGETS = {_list_literal(targets)}",
        r"^CROSS\s*=\s*\[.*?\]": f"CROSS   = {_list_literal(cross)}",
        r"^HOST\s*=\s*\[.*?\]": f"HOST    = {_list_literal(host)}",
        r"^PANEL\s*=\s*\[.*?\]": f"PANEL = {_list_literal(panel)}",
        r'^TARGET_DIR\s*=\s*".*?"': 'TARGET_DIR = "target_seqs/original"',
        r'^PARAMS\s*=\s*".*?"': 'PARAMS = "params.txt"',
        r'^RUN_ID\s*=\s*".*?"': f'RUN_ID = "{inner_run_id}"',
    }

    result = template
    for pattern, replacement in replacements.items():
        result = re.sub(pattern, replacement, result, count=1, flags=re.MULTILINE)

    return result


def _generate_snakefile(
    run_dir: Path,
    targets: list[str],
    cross: list[str],
    host: list[str],
    panel: list[str],
    inner_run_id: str = "",
) -> None:
    """Generate Snakefile in the run directory from the template."""
    snakefile_content = _build_snakefile(targets, cross, host, panel, inner_run_id)
    (run_dir / "Snakefile").write_text(snakefile_content)


def _run_snakemake(run_dir: Path, config_args: list[str], cores: int, dry_run: bool) -> int:
    """Execute snakemake in the run directory.

    Returns the process exit code.
    """
    # gpu=1 serializes the evaluate rules on a GPU box; where there is no GPU
    # the Snakefile prices them at 0 so they overlap freely (see GPU_COST).
    cmd = ["snakemake", "-s", "Snakefile", "--cores", str(cores),
           "--resources", "gpu=1"]

    if config_args:
        cmd += ["--config"] + config_args

    if dry_run:
        cmd.append("--dry-run")

    print(f"Running: {' '.join(cmd)}")
    print(f"Working directory: {run_dir.resolve()}", flush=True)

    started_at = time.time()
    result = subprocess.run(cmd, cwd=str(run_dir))
    if not dry_run:
        n_warnings = _print_run_warnings(run_dir, since=started_at)
        if result.returncode != 0:
            _print_failure_explanation(run_dir)
        else:
            _print_funnel_summary(run_dir, since=started_at)
            if n_warnings:
                print(f"\nPipeline finished with {n_warnings} warning(s); review them "
                      f"before using the results.", file=sys.stderr)
    return result.returncode


def _print_run_warnings(run_dir: Path, since: float | None = None) -> int:
    """Print evaluate-mode warnings (zero coverage, rescue); return how many."""
    warnings = run_warnings(run_dir, since=since)
    if warnings:
        print("\nWARNINGS:", file=sys.stderr)
        for w in warnings:
            print(f"  - {w.message}", file=sys.stderr)
    return len(warnings)


def _print_funnel_summary(run_dir: Path, since: float | None = None) -> None:
    """Name the filters that removed the most candidates in a finished run."""
    summaries = [f.summary for f in run_funnels(run_dir, since=since) if f.summary]
    if summaries:
        print("\nWhere filters narrowed the candidates:", file=sys.stderr)
        for summary in summaries:
            print(f"  - {summary}", file=sys.stderr)


def _print_failure_explanation(run_dir: Path) -> None:
    """Name the filter that left a pipeline step with no candidates, if any."""
    diagnoses = explain_run(run_dir)
    if not diagnoses:
        return
    print("\nThe pipeline stopped because a filter removed every candidate:", file=sys.stderr)
    for d in diagnoses:
        print(f"  - {d.message}", file=sys.stderr)


def cmd_design(args):
    """Run the design pipeline."""
    params_file = Path(args.params)
    if not params_file.exists():
        print(f"Error: params file '{params_file}' not found.", file=sys.stderr)
        sys.exit(1)

    params = parse_params(params_file)

    targets = parse_list_param(params, "TARGETS")
    cross = parse_list_param(params, "CROSS")
    host = parse_list_param(params, "HOST")
    panel = parse_list_param(params, "PANEL")

    if args.multiplex:
        if not panel:
            print("Error: --multiplex requires PANEL to be set in params.txt", file=sys.stderr)
            sys.exit(1)
        all_targets = list(set(panel + host))
    else:
        if not targets:
            print("Error: TARGETS must be set in params.txt", file=sys.stderr)
            sys.exit(1)
        all_targets = list(set(targets + cross + host))

    run_id = args.runid or datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir = _setup_run_dir(run_id, params_file, all_targets)

    inner_run_id = datetime.now().strftime("%Y%m%d_%H%M%S")
    _generate_snakefile(run_dir, targets, cross, host, panel, inner_run_id)

    config_args = []
    if args.probe:
        config_args.append("probe=1")
    if args.multiplex:
        config_args.append("multiplex=1")

    rc = _run_snakemake(run_dir, config_args, args.cores, args.dry_run)
    sys.exit(rc)


def cmd_evaluate(args):
    """Run the evaluate pipeline."""
    params_file = Path(args.params)
    if not params_file.exists():
        print(f"Error: params file '{params_file}' not found.", file=sys.stderr)
        sys.exit(1)

    params = parse_params(params_file)

    targets = parse_list_param(params, "TARGETS")
    cross = parse_list_param(params, "CROSS")
    host = parse_list_param(params, "HOST")

    if not targets:
        print("Error: TARGETS must be set in params.txt for evaluate mode", file=sys.stderr)
        sys.exit(1)

    all_targets = list(set(targets + cross + host))

    run_id = args.runid or datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir = _setup_run_dir(run_id, params_file, all_targets)

    inner_run_id = datetime.now().strftime("%Y%m%d_%H%M%S")
    _generate_snakefile(run_dir, targets, cross, host, panel=[], inner_run_id=inner_run_id)

    config_args = ["evaluate=1"]
    if args.pset:
        pset_path = Path(args.pset).resolve()
        # Copy pset file into run dir for reproducibility
        shutil.copy2(pset_path, run_dir / pset_path.name)
        config_args.append(f"pset={pset_path.name}")
    else:
        config_args.append(f"for={args.forward}")
        config_args.append(f"rev={args.reverse}")
        if args.probe:
            config_args.append(f"pro={args.probe}")

    rc = _run_snakemake(run_dir, config_args, args.cores, args.dry_run)
    sys.exit(rc)


# ---------------------------------------------------------------------------
# fetch helpers
# ---------------------------------------------------------------------------

# Boolean flags: only add --flag when value is TRUE
_BOOLEAN_FLAGS = {
    "refseq_only",
    "is_sars_cov2",
    "is_alphainfluenza",
    "genbank_metadata",
    "proteins_complete",
}

# Flags that accept explicit true/false values
_TRUE_FALSE_FLAGS = {
    "annotated",
    "lab_passaged",
}

# Columns that are metadata only (not passed to gget)
_METADATA_COLUMNS = {"Pathogen", "Pathogen_abb", "Gene Segment", "Target name",
                      "Primer name", "query_id", "expected_count", "latest_count",
                      "diff", "Forward", "Reverse", "Probe", "subtype_filter",
                      "source", "pathoplexus_organism"}

# Max-date columns to strip when monitoring (monitor always fetches up to the latest)
_MAX_DATE_COLUMNS = {"max_collection_date", "max_release_date"}


def _extract_spreadsheet_id(url: str) -> str:
    """Extract the spreadsheet ID from a Google Sheets URL."""
    match = re.search(r"/spreadsheets/d/([a-zA-Z0-9_-]+)", url)
    if not match:
        print(f"Error: cannot extract spreadsheet ID from URL: {url}", file=sys.stderr)
        sys.exit(1)
    return match.group(1)


def _download_spreadsheet_csv(spreadsheet_id: str) -> str:
    """Download a Google Sheets spreadsheet as CSV (must be publicly shared)."""
    export_url = f"https://docs.google.com/spreadsheets/d/{spreadsheet_id}/export?format=csv"

    # Try urllib first, fall back to curl if SSL fails
    try:
        with urllib.request.urlopen(export_url) as resp:
            return resp.read().decode("utf-8")
    except urllib.error.URLError:
        pass

    # Fallback: use curl
    try:
        result = subprocess.run(
            ["curl", "-s", "-L", export_url],
            capture_output=True, text=True, check=True,
        )
        return result.stdout
    except (subprocess.CalledProcessError, FileNotFoundError) as e:
        print(f"Error downloading spreadsheet: {e}", file=sys.stderr)
        print("Make sure the spreadsheet is shared with 'Anyone with the link'.", file=sys.stderr)
        sys.exit(1)


def _is_empty(value) -> bool:
    """Check if a value is empty/missing."""
    if value is None:
        return True
    val_str = str(value).strip().lower()
    return val_str in ("", "n/a", "na", "nan", "none")


def _parse_boolean(value) -> str | None:
    """Parse a boolean-like value. Returns 'true', 'false', or None."""
    if _is_empty(value):
        return None
    val_str = str(value).strip().upper()
    if val_str == "TRUE":
        return "true"
    if val_str == "FALSE":
        return "false"
    return None


def _is_example_row(row: list[str]) -> bool:
    """Whether column A marks a sheet row as a template example, which is skipped."""
    return bool(row) and row[0].strip().lower() in ("example", "examples", "examples/definition")


def _empty_sheet_message(csv_text: str) -> str:
    """Why a mastersheet gave no rows to monitor, with what to change.

    The usual cause is filling in one of the template's example rows: they are
    skipped, and the sheet then loads nothing with no hint as to why.
    """
    rows = list(csv.reader(io.StringIO(csv_text)))[3:]
    n_examples = sum(1 for r in rows if _is_example_row(r))
    if n_examples:
        return (f"No rows to monitor. All {n_examples} filled-in row(s) are marked "
                "'example' in column A, and example rows are skipped. Clear that cell "
                "on the rows you want to monitor (or add them as new rows below).")
    return ("No rows to monitor. Each row needs a TaxID (NCBI) or a "
            "pathoplexus_organism (Pathoplexus).")


def _load_spreadsheet(csv_text: str) -> tuple[list[str], list[dict]]:
    """Parse the mastersheet CSV and return (headers, data_rows).

    Spreadsheet layout:
      Row 0: category headers (ignored)
      Row 1: column headers
      Row 2: descriptions/examples (ignored)
      Row 3+: data
    """
    reader = csv.reader(io.StringIO(csv_text))
    rows = list(reader)

    if len(rows) < 4:
        print("Error: spreadsheet must have at least 4 rows.", file=sys.stderr)
        sys.exit(1)

    # Stripped: the published template shipped " subtype_filter" with a leading
    # space, which then matched no known column and reached gget as a bad flag.
    headers = [h.strip() for h in rows[1]]

    # Find TaxID column — gget arguments start here
    try:
        taxid_idx = headers.index("TaxID")
    except ValueError:
        print("Error: 'TaxID' column not found in spreadsheet.", file=sys.stderr)
        sys.exit(1)

    # Find metadata column indices
    metadata_indices = {}
    for col in _METADATA_COLUMNS:
        if col in headers:
            metadata_indices[col] = headers.index(col)

    data_rows = []
    for row in rows[3:]:
        if len(row) <= taxid_idx:
            continue

        # Skip example/template rows
        if _is_example_row(row):
            continue

        row_dict = {}
        # Columns from TaxID onwards → gget arguments
        for i in range(taxid_idx, len(headers)):
            if i < len(row):
                row_dict[headers[i]] = row[i]
            else:
                row_dict[headers[i]] = ""

        # Add metadata columns
        for col, idx in metadata_indices.items():
            if idx < len(row):
                row_dict[col] = row[idx]
            else:
                row_dict[col] = ""

        # A row needs something to fetch: an NCBI TaxID or a Pathoplexus organism.
        if _is_empty(row_dict.get("TaxID")) and _is_empty(row_dict.get("pathoplexus_organism")):
            continue

        data_rows.append(row_dict)

    return headers, data_rows


def _build_gget_command(row: dict, output_dir: str) -> list[str] | None:
    """Build a gget virus command (via our wrapper) from a spreadsheet row."""
    taxid = row.get("TaxID")
    if _is_empty(taxid):
        return None

    cmd = [*GGET_VIRUS, str(taxid).strip(), "--out", output_dir]

    for col, value in row.items():
        if col in _METADATA_COLUMNS or col == "TaxID":
            continue
        if _is_empty(value):
            continue

        if col in _BOOLEAN_FLAGS:
            if _parse_boolean(value) == "true":
                cmd.append(f"--{col}")
        elif col in _TRUE_FALSE_FLAGS:
            bool_val = _parse_boolean(value)
            if bool_val is not None:
                cmd.extend([f"--{col}", bool_val])
        else:
            cmd.extend([f"--{col}", str(value).strip()])

    return cmd


def _make_target_name(row: dict) -> str:
    """Get target name from the 'Target name' column, falling back to Pathogen_abb."""
    target_name = str(row.get("Target name", "")).strip()
    if target_name:
        return target_name

    abb = str(row.get("Pathogen_abb", "")).strip()
    if not abb:
        abb = str(row.get("Pathogen", "unknown")).strip().replace(" ", "_")

    segment = str(row.get("Gene Segment", "")).strip()
    if segment and segment.lower() != "non-segmented":
        return f"{abb}_{segment}"
    return abb


def _fasta_stats(fasta_path: Path) -> None:
    """Print sequence count and length distribution for a FASTA file."""
    lengths = []
    current_len = 0
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                if current_len > 0:
                    lengths.append(current_len)
                current_len = 0
            else:
                current_len += len(line.strip())
        if current_len > 0:
            lengths.append(current_len)

    if not lengths:
        print(f"  {fasta_path.name}: 0 sequences")
        return

    lengths.sort()
    n = len(lengths)
    p5 = lengths[max(0, int(n * 0.05))]
    p95 = lengths[min(n - 1, int(n * 0.95))]
    med = lengths[n // 2]

    print(f"  {fasta_path.name}: {n} sequences, "
          f"median {med:,} bp, range {lengths[0]:,}–{lengths[-1]:,} bp")

    # Histogram between p5 and p95
    if p5 == p95 or n < 3:
        return

    n_bins = 10
    bin_width = (p95 - p5) / n_bins
    bins = [0] * n_bins
    below = 0
    above = 0
    for l in lengths:
        if l < p5:
            below += 1
        elif l >= p95:
            above += 1
        else:
            idx = min(int((l - p5) / bin_width), n_bins - 1)
            bins[idx] += 1

    max_count = max(bins) if max(bins) > 0 else 1
    bar_max = 30

    print(f"  Length distribution (p5={p5:,}, p95={p95:,}):")
    if below:
        print(f"    <{p5:>8,}: {below:>5}")
    for i, count in enumerate(bins):
        lo = int(p5 + i * bin_width)
        hi = int(p5 + (i + 1) * bin_width)
        bar = "█" * int(count / max_count * bar_max) if count else ""
        print(f"    {lo:>8,}–{hi:<8,}: {count:>5} {bar}")
    if above:
        print(f"    >{p95:>8,}: {above:>5}")


def cmd_fetch(args):
    """Fetch virus sequences from NCBI using gget virus."""
    if not args.dry_run and not shutil.which("gget"):
        print("Error: 'gget' is not installed. Run: pip install gget", file=sys.stderr)
        sys.exit(1)

    params_file = Path(args.params)
    if not params_file.exists():
        print(f"Error: params file '{params_file}' not found.", file=sys.stderr)
        sys.exit(1)

    params = parse_params(params_file)

    # Get spreadsheet URL from params or CLI
    spreadsheet_url = args.url or str(params.get("SPREADSHEET_URL", "")).strip()
    if not spreadsheet_url:
        print("Error: no spreadsheet URL. Set SPREADSHEET_URL in params.txt or use --url.", file=sys.stderr)
        sys.exit(1)

    # Get query IDs to filter
    if args.query_ids:
        query_ids = {q.strip() for q in args.query_ids}
    else:
        query_ids_param = parse_list_param(params, "QUERY_IDS")
        query_ids = set(query_ids_param) if query_ids_param else None

    # Download and parse spreadsheet
    spreadsheet_id = _extract_spreadsheet_id(spreadsheet_url)
    print(f"Downloading spreadsheet {spreadsheet_id}...")
    csv_text = _download_spreadsheet_csv(spreadsheet_id)
    _, data_rows = _load_spreadsheet(csv_text)

    # Filter by query IDs if specified
    if query_ids is not None:
        data_rows = [r for r in data_rows if str(r.get("query_id", "")).strip() in query_ids]
        if not data_rows:
            print(f"Error: no rows match query IDs: {query_ids}", file=sys.stderr)
            sys.exit(1)

    print(f"Processing {len(data_rows)} query(ies)...")

    # Ensure output directory exists
    out_dir = Path(args.outdir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Save spreadsheet CSV with timestamp for reproducibility
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    mastersheet_name = f"mastersheet_{timestamp}.csv"
    csv_path = out_dir / mastersheet_name
    csv_path.write_text(csv_text, encoding="utf-8")
    print(f"Saved spreadsheet to {csv_path}")

    results = []
    for i, row in enumerate(data_rows):
        target_name = _make_target_name(row)
        query_id = str(row.get("query_id", "")).strip()
        pathogen = str(row.get("Pathogen", "")).strip()

        # Temporary output dir for gget
        gget_out = out_dir / f".gget_tmp_{query_id}_{target_name}"
        gget_out.mkdir(parents=True, exist_ok=True)

        cmd = _build_gget_command(row, str(gget_out))
        if not cmd:
            print(f"  [{i+1}/{len(data_rows)}] Skipping {pathogen} (no TaxID)")
            continue

        print(f"\n[{i+1}/{len(data_rows)}] {pathogen} → {target_name}")
        print(f"  Command: {' '.join(cmd)}")

        if args.dry_run:
            results.append({"name": target_name, "status": "dry-run"})
            shutil.rmtree(gget_out, ignore_errors=True)
            continue

        try:
            subprocess.run(cmd, check=True)

            # Find the output FASTA and move to target_seqs/original/
            fasta_files = list(gget_out.glob("*.fa")) + list(gget_out.glob("*.fasta"))
            if fasta_files:
                safe_name = re.sub(r"[^\w.\-]", "_", target_name)
                dest = (out_dir / f"{safe_name}.fa").resolve()
                if out_dir.resolve() not in dest.parents:
                    print(f"  Error: invalid target name '{target_name}'")
                    continue
                shutil.move(str(fasta_files[0]), str(dest))
                # Filter by subtype if specified
                subtype = str(row.get("subtype_filter", "")).strip()
                if subtype:
                    n_filtered = _filter_fasta_by_subtype(dest, subtype)
                    if n_filtered > 0:
                        print(f"  Filtered by subtype '{subtype}': removed {n_filtered} sequence(s)")
                # Remove duplicate sequences
                n_deduped = _deduplicate_fasta(dest)
                if n_deduped > 0:
                    print(f"  Removed {n_deduped} duplicate sequence(s)")
                # Count sequences
                with open(dest) as f:
                    n_seqs = sum(1 for line in f if line.startswith(">"))
                print(f"  → {dest} ({n_seqs} unique sequences)")
                results.append({"name": target_name, "status": "success", "count": n_seqs, "path": dest})
            else:
                print(f"  Warning: no FASTA output found in {gget_out}")
                results.append({"name": target_name, "status": "no_output"})
        except subprocess.CalledProcessError as e:
            print(f"  Error: gget failed with exit code {e.returncode}")
            results.append({"name": target_name, "status": "error"})
        finally:
            shutil.rmtree(gget_out, ignore_errors=True)

    # Summary
    success = [r for r in results if r["status"] == "success"]
    errors = [r for r in results if r["status"] == "error"]
    print(f"\nDone: {len(success)} succeeded, {len(errors)} failed out of {len(results)} total.")

    # Update fetch log (append new entries, replace if same fasta_file exists)
    if success:
        log_path = out_dir / "fetch_log.csv"

        # Read existing log entries
        existing = {}
        if log_path.exists():
            with open(log_path, "r", newline="", encoding="utf-8") as f:
                reader = csv.DictReader(f)
                for row in reader:
                    existing[row["fasta_file"]] = row

        # Update with new entries (replaces existing same-name files)
        for r in success:
            fname = f"{r['name']}.fa"
            existing[fname] = {
                "fasta_file": fname,
                "sequences": r["count"],
                "mastersheet": mastersheet_name,
            }

        # Write back
        with open(log_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=["fasta_file", "sequences", "mastersheet"])
            writer.writeheader()
            for row in sorted(existing.values(), key=lambda r: r["fasta_file"]):
                writer.writerow(row)

        print(f"Updated {log_path}")

    # Show stats for fetched files
    if success:
        print(f"\n{'='*60}")
        print("Sequence statistics")
        print("="*60)
        for r in success:
            _fasta_stats(r["path"])


# ---------------------------------------------------------------------------
# monitor helpers
# ---------------------------------------------------------------------------

def _extract_accessions(fasta_path: Path) -> set[str]:
    """Extract accession IDs from FASTA headers (first whitespace-delimited token)."""
    accessions = set()
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                acc = line[1:].strip().split()[0]
                accessions.add(acc)
    return accessions


def _filter_fasta_by_accessions(
    source: Path, accessions: set[str], dest: Path
) -> int:
    """Write sequences whose accession is in the set to dest. Returns count."""
    count = 0
    writing = False
    with open(source) as fin, open(dest, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                acc = line[1:].strip().split()[0]
                writing = acc in accessions
                if writing:
                    count += 1
            if writing:
                fout.write(line)
    return count


def _validate_fasta_path(fasta_path) -> Path:
    """Resolve and validate a FASTA path. Guards against path traversal."""
    p = os.path.realpath(fasta_path)
    # Reject paths containing traversal components
    if ".." in Path(fasta_path).parts:
        raise ValueError(f"Refusing path with traversal: {fasta_path}")
    if not os.path.isfile(p):
        raise ValueError(f"FASTA path is not a regular file: {p}")
    return Path(p)


def _filter_fasta_by_subtype(fasta_path: Path, subtype_pattern: str) -> int:
    """Filter FASTA in place, keeping only sequences whose header matches the subtype pattern.

    The pattern is matched against the full header line (case-insensitive).
    Shell-style wildcards are supported: * matches anything, ? matches one char.
    Example: "H5N1", "H5N*", "H5*"

    Returns the number of sequences removed.
    """
    import fnmatch
    fasta_path = _validate_fasta_path(fasta_path)
    pattern = subtype_pattern.strip()
    if not pattern:
        return 0

    # Wrap pattern to match anywhere in the header (e.g., "H5N1" → "*H5N1*")
    if not pattern.startswith("*"):
        pattern = "*" + pattern
    if not pattern.endswith("*"):
        pattern = pattern + "*"

    kept = []
    current_header = None
    current_seq_lines: list[str] = []
    n_total = 0

    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                if current_header is not None:
                    n_total += 1
                    if fnmatch.fnmatch(current_header.lower(), pattern.lower()):
                        kept.append((current_header, current_seq_lines))
                current_header = line
                current_seq_lines = []
            else:
                current_seq_lines.append(line)
        if current_header is not None:
            n_total += 1
            if fnmatch.fnmatch(current_header.lower(), pattern.lower()):
                kept.append((current_header, current_seq_lines))

    n_removed = n_total - len(kept)
    if n_removed > 0:
        with open(fasta_path, "w") as f:
            for header, seq_lines in kept:
                f.write(header)
                for sl in seq_lines:
                    f.write(sl)

    return n_removed


def _deduplicate_fasta(fasta_path) -> int:
    """Remove duplicate sequences (same content, different accessions) in place.

    Keeps the first accession encountered for each unique sequence.
    Returns the number of duplicates removed.
    """
    fasta_path = _validate_fasta_path(fasta_path)

    seen_seqs: dict[str, str] = {}  # sequence -> first header
    current_header = None
    current_seq_parts: list[str] = []
    entries: list[tuple[str, str]] = []  # (header_line, sequence)

    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                if current_header is not None:
                    seq = "".join(current_seq_parts).upper()
                    entries.append((current_header, seq))
                current_header = line
                current_seq_parts = []
            else:
                current_seq_parts.append(line.strip())
        if current_header is not None:
            seq = "".join(current_seq_parts).upper()
            entries.append((current_header, seq))

    n_before = len(entries)
    unique_entries: list[tuple[str, str]] = []
    for header, seq in entries:
        if seq not in seen_seqs:
            seen_seqs[seq] = header
            unique_entries.append((header, seq))

    n_removed = n_before - len(unique_entries)
    if n_removed > 0:
        with open(fasta_path, "w") as f:
            for header, seq in unique_entries:
                f.write(header)
                # Write sequence in 80-char lines
                for i in range(0, len(seq), 80):
                    f.write(seq[i:i+80] + "\n")

    return n_removed



# Fetch overlap for repeat monitor runs, to avoid missing late-indexed sequences.
_MONITOR_OVERLAP_DAYS = 7


def _narrow_to_new_releases(row: dict, prev_date_str: str) -> str | None:
    """Limit a repeat monitor fetch to what NCBI released since the last one.

    Moves ``min_release_date`` up to the previous fetch date (``YYYYMMDD``) minus
    an overlap, unless the row already asks for a later date, and returns the
    value used (None if ``prev_date_str`` is not a date). Only the release date:
    sequences are deposited months or years after collection, so also moving
    ``min_collection_date`` filtered out nearly every new sequence. The user's
    own collection-date bounds are left as they are.
    """
    try:
        prev_date = datetime.strptime(prev_date_str, "%Y%m%d")
    except ValueError:
        return None
    cutoff = (prev_date - timedelta(days=_MONITOR_OVERLAP_DAYS)).strftime("%Y-%m-%d")
    orig = str(row.get("min_release_date", "")).strip()
    # Use whichever is later: spreadsheet value or cutoff
    if not orig or orig < cutoff:
        row["min_release_date"] = cutoff
    return row["min_release_date"]


def _no_new_releases_result(target_name: str, prev_acc_file: Path, date_dir: Path) -> dict:
    """Fetch result for a repeat run where nothing passed gget's filters.

    That is a quiet day -- NCBI released nothing in the window -- not a failure.
    The previous accession list is carried forward into ``date_dir`` so the next
    run narrows from today and still recognises sequences already reported.
    """
    (date_dir / f"{target_name}_accessions.txt").write_text(prev_acc_file.read_text())
    return {
        "target_name": target_name,
        "status": "success",
        "fasta_path": None,
        "new_fasta_path": None,
        "metadata_path": None,
        "new_accessions": set(),
        "revised_accessions": set(),
        "total_count": 0,
        "new_count": 0,
        "revised_count": 0,
        "is_first_fetch": False,
    }


def _fetch_source(row: dict) -> str:
    """Which database a target row is fetched from. Defaults to NCBI."""
    source = str(row.get("source", "")).strip().lower() or "ncbi"
    if source not in ("ncbi", "pathoplexus"):
        raise ValueError(f"unknown source {source!r} (expected 'ncbi' or 'pathoplexus')")
    return source


def _pathoplexus_fetch(
    row: dict, target_name: str, date_dir: Path, prev_acc: set[str], is_first: bool
) -> dict:
    """Fetch one target from Pathoplexus, in the shape ``_monitor_fetch`` returns.

    Pathoplexus does its own diffing -- it pulls the matching accessions first
    and downloads only the unseen ones -- so unlike the gget path there is never
    a full FASTA to filter down.
    """
    organism = str(row.get("pathoplexus_organism", "")).strip()
    if not organism:
        print("  Skipping (no pathoplexus_organism)")
        return {"target_name": target_name, "status": "error"}

    # Spreadsheets use "Gene Segment"; the GUI's manual setup writes "segment".
    segment = str(row.get("Gene Segment") or row.get("segment") or "").strip()
    if segment.lower() in ("", "non-segmented", "main"):
        segment = None

    filters = {k: v for k, v in row.items() if k not in _METADATA_COLUMNS and k != "TaxID"}
    try:
        result = pathoplexus.fetch(
            organism, filters, date_dir / ".pathoplexus_tmp",
            known_accessions=prev_acc, segment=segment)
    except pathoplexus.PathoplexusError as e:
        print(f"  Error: {e}")
        return {"target_name": target_name, "status": "error"}

    current = result["all_accessions"]
    new_acc, revised_acc = result["new_accessions"], result["revised_accessions"]
    print(f"  {len(current)} sequence(s) match on Pathoplexus ({organism}"
          f"{'/' + segment if segment else ''})")

    if not current:
        shutil.rmtree(date_dir / ".pathoplexus_tmp", ignore_errors=True)
        if is_first:
            print("  Warning: no sequences matched the fetch settings")
            return {"target_name": target_name, "status": "no_output"}

    # Keep the accession history even when nothing is new, so the next run still
    # recognises everything already reported.
    acc_file = date_dir / f"{target_name}_accessions.txt"
    acc_file.write_text("\n".join(sorted(current)) + "\n" if current else "")

    new_fasta = dated_meta = None
    if result["fasta_path"]:
        new_fasta = date_dir / f"{target_name}_new.fa"
        shutil.move(str(result["fasta_path"]), str(new_fasta))
        n_deduped = _deduplicate_fasta(new_fasta)
        if n_deduped:
            print(f"  Removed {n_deduped} duplicate sequence(s)")
    if result["metadata_path"]:
        dated_meta = date_dir / f"{target_name}_metadata.csv"
        shutil.move(str(result["metadata_path"]), str(dated_meta))
    shutil.rmtree(date_dir / ".pathoplexus_tmp", ignore_errors=True)

    if is_first:
        print(f"  First fetch — all {len(new_acc)} sequences are new")
    else:
        print(f"  New sequences: {len(new_acc)}, revised: {len(revised_acc)}")

    return {
        "target_name": target_name,
        "status": "success",
        "source": "pathoplexus",
        "fasta_path": new_fasta,
        "new_fasta_path": new_fasta,
        "metadata_path": dated_meta,
        "new_accessions": new_acc,
        "revised_accessions": revised_acc,
        "total_count": len(current),
        "new_count": len(new_acc),
        "revised_count": len(revised_acc),
        "is_first_fetch": is_first,
    }


def _monitor_fetch(
    data_rows: list[dict],
    work_dir: Path,
    date_dir: Path,
    date_str: str,
    dry_run: bool = False,
) -> dict[str, dict]:
    """Fetch sequences for monitoring. Returns per-target results.

    Fetched FASTA files are stored in date_dir/{target_name}.fa.
    Previous fetches are found by scanning sibling date directories
    under work_dir.

    Result dict per target:
        target_name, fasta_path, metadata_path, new_accessions,
        total_count, new_count, is_first_fetch
    """
    # Group rows by target name
    target_groups: dict[str, list[dict]] = {}
    for row in data_rows:
        name = _make_target_name(row)
        target_groups.setdefault(name, []).append(row)

    results = {}

    for target_name, rows in target_groups.items():
        # Use the first row to build gget command (same TaxID for same pathogen)
        # Strip max-date columns so monitor always fetches up to the latest
        row = {k: v for k, v in rows[0].items() if k not in _MAX_DATE_COLUMNS}
        pathogen = str(row.get("Pathogen", "")).strip()
        print(f"\n{'='*50}")
        print(f"Fetching: {pathogen} ({target_name})")

        dated_fasta = date_dir / f"{target_name}.fa"
        dated_meta = date_dir / f"{target_name}_metadata.csv"

        # Find previous fetch by scanning sibling date directories for accession lists
        prev_acc_files = sorted(
            [d / f"{target_name}_accessions.txt"
             for d in work_dir.iterdir()
             if d.is_dir() and d.name != date_str
             and (d / f"{target_name}_accessions.txt").exists()],
            key=lambda p: p.parent.name,
            reverse=True,
        )

        is_first = len(prev_acc_files) == 0
        prev_acc = (set() if is_first
                    else set(prev_acc_files[0].read_text().split()))

        try:
            source = _fetch_source(row)
        except ValueError as e:
            print(f"  Error: {e}")
            results[target_name] = {"target_name": target_name, "status": "error"}
            continue

        if source == "pathoplexus":
            if dry_run:
                print(f"  Would fetch from Pathoplexus: "
                      f"{row.get('pathoplexus_organism', '(no organism)')}")
                results[target_name] = {"target_name": target_name, "status": "dry-run"}
                continue
            results[target_name] = _pathoplexus_fetch(
                row, target_name, date_dir, prev_acc, is_first)
            continue

        # For subsequent fetches, only download what NCBI has published since
        # the last one, instead of the entire history.
        if not is_first:
            prev_date_str = prev_acc_files[0].parent.name  # directory name is YYYYMMDD
            cutoff = _narrow_to_new_releases(row, prev_date_str)
            if cutoff:
                print(f"  Narrowing fetch window: min_release_date → {cutoff} "
                      f"(prev fetch: {prev_date_str})")

        if dry_run:
            cmd = _build_gget_command(row, str(date_dir / ".gget_tmp"))
            print(f"  Command: {' '.join(cmd)}")
            print(f"  Output: {dated_fasta}")
            results[target_name] = {
                "target_name": target_name,
                "status": "dry-run",
            }
            continue

        # Run gget
        gget_tmp = date_dir / ".gget_tmp"
        gget_tmp.mkdir(parents=True, exist_ok=True)

        cmd = _build_gget_command(row, str(gget_tmp))
        if not cmd:
            print(f"  Skipping (no TaxID)")
            continue

        try:
            subprocess.run(cmd, check=True)
        except subprocess.CalledProcessError as e:
            print(f"  Error: gget failed with exit code {e.returncode}")
            results[target_name] = {"target_name": target_name, "status": "error"}
            shutil.rmtree(gget_tmp, ignore_errors=True)
            continue

        # Move FASTA output
        fasta_files = list(gget_tmp.glob("*.fa")) + list(gget_tmp.glob("*.fasta"))
        meta_files = list(gget_tmp.glob("*_metadata.csv"))

        if not fasta_files:
            shutil.rmtree(gget_tmp, ignore_errors=True)
            if is_first:
                # Nothing to compare against yet, so this is the user's query
                # matching no sequences at all -- worth flagging.
                print(f"  Warning: no sequences matched the fetch settings")
                results[target_name] = {"target_name": target_name, "status": "no_output"}
                continue
            print(f"  No sequences released since the last fetch "
                  f"({prev_acc_files[0].parent.name})")
            results[target_name] = _no_new_releases_result(
                target_name, prev_acc_files[0], date_dir)
            continue

        shutil.move(str(fasta_files[0]), str(dated_fasta))
        if meta_files:
            shutil.move(str(meta_files[0]), str(dated_meta))
        shutil.rmtree(gget_tmp, ignore_errors=True)

        # Remove duplicate sequences (same content, different accessions)
        n_deduped = _deduplicate_fasta(dated_fasta)
        if n_deduped > 0:
            print(f"  Removed {n_deduped} duplicate sequence(s)")

        # Count fetched sequences and diff against previous
        current_acc = _extract_accessions(dated_fasta)
        total_count = len(current_acc)
        print(f"  Fetched {total_count} unique sequences → {dated_fasta.name}")

        # A re-deposited sequence comes back under a bumped version, so split
        # those out rather than announcing them as discoveries.
        new_acc, revised_acc = pathoplexus.classify(current_acc, prev_acc)
        if not is_first:
            print(f"  Previous: {prev_acc_files[0].parent.name} ({len(prev_acc)} accessions)")
            print(f"  New sequences: {len(new_acc)}, revised: {len(revised_acc)}")
        else:
            print(f"  First fetch — all {total_count} sequences are new")

        # Write new-only FASTA. Revisions go in too: a revision can change the
        # sequence, so it has to be re-evaluated like anything else.
        new_fasta = None
        if new_acc or revised_acc:
            new_fasta = date_dir / f"{target_name}_new.fa"
            n_written = _filter_fasta_by_accessions(
                dated_fasta, new_acc | revised_acc, new_fasta)
            print(f"  New sequences FASTA: {new_fasta.name} ({n_written} seqs)")

        # Save accession list for future comparison, then delete full FASTA
        acc_file = date_dir / f"{target_name}_accessions.txt"
        acc_file.write_text("\n".join(sorted(current_acc)) + "\n")
        dated_fasta.unlink()
        print(f"  Saved {len(current_acc)} accessions to {acc_file.name} (full FASTA removed)")

        results[target_name] = {
            "target_name": target_name,
            "status": "success",
            "source": "ncbi",
            "fasta_path": new_fasta,
            "new_fasta_path": new_fasta,
            "metadata_path": dated_meta if dated_meta.exists() else None,
            "new_accessions": new_acc,
            "revised_accessions": revised_acc,
            "total_count": total_count,
            "new_count": len(new_acc),
            "revised_count": len(revised_acc),
            "is_first_fetch": is_first,
        }

    return results


def _forget_unevaluated(date_dir: Path, target_name: str) -> None:
    """Drop today's accession list for a target whose evaluation failed.

    That list is what the next run diffs against, so keeping it would mark
    sequences that were never evaluated as already seen -- they would never be
    evaluated at all. Without it, the next run diffs against the previous list
    (or none) and picks them up again.
    """
    (date_dir / f"{target_name}_accessions.txt").unlink(missing_ok=True)


EVALUATE_FAILED_NOTE = ("Evaluate failed, so there is no report for this target. Its new "
                        "sequences will be evaluated again on the next run.\n")


def _build_pset_fa(rows: list[dict], output_path: Path) -> list[str]:
    """Build pset FASTA from spreadsheet rows with Forward/Reverse/Probe.

    Returns list of primer pair IDs written.
    """
    pair_ids = []
    with open(output_path, "w") as f:
        for row in rows:
            fwd = str(row.get("Forward", "")).strip()
            rev = str(row.get("Reverse", "")).strip()
            pro = str(row.get("Probe", "")).strip()
            qid = str(row.get("query_id", "")).strip()

            if not fwd or not rev:
                continue

            primer_name = str(row.get("Primer name", "")).replace(" ", "").strip()
            pair_id = primer_name or (f"query{qid}" if qid else f"pair_{len(pair_ids)+1}")

            f.write(f">{pair_id}_for\n{fwd}\n")
            f.write(f">{pair_id}_rev\n{rev}\n")
            if pro:
                f.write(f">{pair_id}_pro\n{pro}\n")

            pair_ids.append(pair_id)

    return pair_ids


# Columns of a mastersheet built in the GUI (manual setup). Metadata columns
# must precede TaxID: everything from TaxID onwards becomes a gget argument.
MANUAL_SHEET_HEADERS = [
    "Target name", "Primer name", "Forward", "Reverse", "Probe", "subtype_filter",
    "source", "pathoplexus_organism",
    "TaxID", "host", "nuc_completeness", "geographic_location",
    "min_collection_date", "max_collection_date", "min_release_date",
    "min_seq_length", "max_seq_length", "max_ambiguous_chars", "segment", "refseq_only",
]


def _rows_to_sheet_csv(headers: list[str], rows: list[dict]) -> str:
    """Write rows as mastersheet CSV text that ``_load_spreadsheet`` reads back.

    Layout: category row, header row, description row, then one row per dict.
    """
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow([""] * len(headers))
    writer.writerow(headers)
    writer.writerow(["examples/definition:"] + [""] * (len(headers) - 1))
    for row in rows:
        writer.writerow(["" if _is_empty(row.get(h)) else str(row.get(h)).strip()
                         for h in headers])
    return out.getvalue()


def _parse_pset_fasta(text: str) -> list[dict]:
    """Primer sets from a FASTA named ``<set>_for/_rev/_pro`` (or ``_f/_r/_p``).

    Returns ``[{"name", "Forward", "Reverse", "Probe"}]`` for sets with both primers.
    """
    roles = {"f": "Forward", "for": "Forward", "r": "Reverse", "rev": "Reverse",
             "p": "Probe", "pro": "Probe"}
    sets: dict[str, dict] = {}
    name = role = None
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            header = line[1:].split()[0] if line[1:].split() else ""
            base, _, suffix = header.rpartition("_")
            role = roles.get(suffix.lower()) if base else None
            name = base if role else None
            if name:
                sets.setdefault(name, {"name": name, "Forward": "", "Reverse": "", "Probe": ""})
                sets[name][role] = ""
        elif name and line:
            sets[name][role] += line.upper()
    return [s for s in sets.values() if s["Forward"] and s["Reverse"]]


def _add_primers_to_rows(rows: list[dict], primers: list[dict]) -> list[dict]:
    """Attach extra primer sets to every target in ``rows``.

    Each primer set becomes a new row copying its target's fetch settings.
    Targets that gain primers drop their primer-less placeholder rows, and a
    primer name already present for a target is not added twice.
    """
    if not primers:
        return list(rows)
    targets: dict[str, list[dict]] = {}
    for row in rows:
        targets.setdefault(_make_target_name(row), []).append(row)

    out = []
    for target_rows in targets.values():
        kept = [r for r in target_rows
                if not _is_empty(r.get("Forward")) and not _is_empty(r.get("Reverse"))]
        names = {str(r.get("Primer name", "")).strip() for r in kept}
        template = target_rows[0]
        for p in primers:
            if p["name"] in names:
                continue
            names.add(p["name"])
            kept.append(dict(template, **{
                "Primer name": p["name"], "Forward": p["Forward"],
                "Reverse": p["Reverse"], "Probe": p.get("Probe", ""),
            }))
        out.extend(kept)
    return out


def _sheet_with_primers(csv_text: str, primers: list[dict]) -> str:
    """Return mastersheet CSV text with ``primers`` added to every target."""
    if not primers:
        return csv_text
    headers, rows = _load_spreadsheet(csv_text)
    headers = list(headers)
    for col in ("Primer name", "Forward", "Reverse", "Probe"):
        if col not in headers:
            headers.insert(headers.index("TaxID"), col)
    return _rows_to_sheet_csv(headers, _add_primers_to_rows(rows, primers))


def _get_new_seq_table(
    new_accessions: set[str], metadata_path: Path | None
) -> str:
    """Build a text table of new sequences with metadata."""
    if not new_accessions:
        return "No new sequences.\n"

    if not metadata_path or not metadata_path.exists():
        return f"{len(new_accessions)} new sequences (metadata unavailable).\n"

    import pandas as pd
    meta = pd.read_csv(metadata_path)

    # Filter to new accessions
    meta = meta[meta["accession"].isin(new_accessions)]

    if meta.empty:
        return f"{len(new_accessions)} new sequences (not found in metadata).\n"

    # Select display columns. The last three only exist for Pathoplexus, where
    # the restricted-data terms require the accession to be shown with a direct
    # link to its source page and the terms kept alongside it.
    cols = ["accession", "Length", "Geographic Region", "Release date",
            "dataUseTerms", "dataUseTermsRestrictedUntil", "Pathoplexus URL"]
    available = [c for c in cols if c in meta.columns]
    display = meta[available].fillna("—")

    # Width from content, so URLs are not truncated into dead links.
    widths = {c: max(len(c), *(len(str(v)) for v in display[c])) for c in available}

    lines = [f"{len(new_accessions)} new sequence(s):\n"]
    header = "  ".join(f"{c:<{widths[c]}}" for c in available)
    lines.append(header)
    lines.append("-" * len(header))

    for _, row in display.iterrows():
        lines.append("  ".join(f"{str(row[c]):<{widths[c]}}" for c in available))

    return "\n".join(lines) + "\n"


def _data_use_notice(accessions: set[str], metadata_path: Path | None) -> str:
    """Terms notice for any restricted records in this batch.

    Pathoplexus restricted data may be used by anyone who accepts its terms, but
    passing it on means stating those terms wherever the data is shown. Returns
    an empty string when nothing in the batch is restricted.
    """
    if not accessions or not metadata_path or not metadata_path.exists():
        return ""

    import pandas as pd
    meta = pd.read_csv(metadata_path)
    if "dataUseTerms" not in meta.columns:
        return ""

    restricted = meta[meta["accession"].isin(accessions)
                      & (meta["dataUseTerms"] == "RESTRICTED")]
    if restricted.empty:
        return ""

    urls = sorted(set(restricted["dataUseTermsUrl"].dropna()))
    until = sorted(set(restricted["dataUseTermsRestrictedUntil"].dropna()))
    notice = [
        f"\nNOTE: {len(restricted)} of these sequences are Pathoplexus "
        "Restricted-Use Data.",
        "Using them means accepting the Data Use Terms: acknowledge the "
        "submitters by",
        "accession (or a SeqSet), link back to Pathoplexus, and keep the terms "
        "with the data",
        "if you pass it on.",
    ]
    if until:
        # Each record has its own expiry; a batch can span dozens, so give the
        # span rather than listing them.
        span = until[0] if len(until) == 1 else f"between {until[0]} and {until[-1]}"
        notice.append(f"Becomes Open Data {'on ' + span if len(until) == 1 else span}.")
    notice.extend(f"Terms: {u}" for u in urls)
    return "\n".join(notice) + "\n"


def _read_excel_summary(xlsx_path: Path) -> str:
    """Extract summary sheet content from an evaluate Excel file as text."""
    from openpyxl import load_workbook

    wb = load_workbook(xlsx_path, read_only=True)
    if "summary" not in wb.sheetnames:
        return "(no summary sheet)\n"

    ws = wb["summary"]
    lines = []
    for row in ws.iter_rows(values_only=True):
        vals = [str(v) if v is not None else "" for v in row]
        if any(vals):
            lines.append("  ".join(vals))

    wb.close()
    return "\n".join(lines) + "\n" if lines else "(empty summary)\n"


def _monitor_evaluate(
    target_name: str,
    target_fasta: Path,
    pset_fa: Path,
    params_file: Path,
    date_dir: Path,
    cores: int,
    reuse: bool = False,
) -> Path | None:
    """Run evaluate for a target with a pset.

    Returns ``(output dir or None, warning messages)``.
    """
    eval_dir = date_dir / target_name
    if not reuse and eval_dir.exists():
        shutil.rmtree(eval_dir)
    eval_dir.mkdir(parents=True, exist_ok=True)

    # Copy inputs into eval dir
    shutil.copy2(params_file, eval_dir / "params.txt")
    shutil.copy2(pset_fa, eval_dir / pset_fa.name)

    # Create target_seqs/original with the target FASTA
    target_seq_dir = eval_dir / "target_seqs" / "original"
    target_seq_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(target_fasta, target_seq_dir / f"{target_name}.fa")

    # Write params.txt with TARGETS
    # Append TARGETS to copied params if not already present
    params_path = eval_dir / "params.txt"
    params_text = params_path.read_text()
    if "TARGETS" not in params_text:
        with open(params_path, "a") as f:
            f.write(f"\nTARGETS = {target_name}\n")
    else:
        import re as _re
        params_text = _re.sub(
            r"^TARGETS\s*=.*$",
            f"TARGETS = {target_name}",
            params_text,
            flags=_re.MULTILINE,
        )
        params_path.write_text(params_text)

    # Generate Snakefile
    inner_run_id = datetime.now().strftime("%Y%m%d_%H%M%S")
    _generate_snakefile(eval_dir, [target_name], [], [], [], inner_run_id)

    # Run snakemake
    config_args = ["evaluate=1", f"pset={pset_fa.name}"]

    print(f"\n  Running evaluate for {target_name}...")
    started_at = time.time()
    rc = subprocess.run(
        ["snakemake", "-s", "Snakefile", "--cores", str(cores),
         "--resources", "gpu=1", "--config"] + config_args,
        cwd=str(eval_dir),
    ).returncode

    if rc != 0:
        print(f"  Evaluate failed for {target_name} (exit code {rc})")
        return None, []

    warnings = [w.message for w in run_warnings(eval_dir, since=started_at)]

    # Find output Excel files
    xlsx_files = list(eval_dir.rglob("*.xlsx"))
    if xlsx_files and warnings:
        print(f"  Evaluate finished with {len(warnings)} warning(s): "
              f"{len(xlsx_files)} report(s) generated")
        for message in warnings:
            print(f"    - {message}")
        return eval_dir, warnings
    elif xlsx_files:
        print(f"  Evaluate complete: {len(xlsx_files)} report(s) generated")
        return eval_dir, warnings
    else:
        print(f"  Warning: no Excel output found")
        return None, warnings


def _email_config(params: dict) -> tuple[str, str]:
    """(sender, password) for report emails.

    params.txt values win; otherwise ``PRIMERCAST_EMAIL_SENDER`` /
    ``PRIMERCAST_EMAIL_PASSWORD`` (on Cloud Run, the password comes from Secret
    Manager — see terraform/monitor.tf).
    """
    sender = str(params.get("EMAIL_SENDER", "")).strip() \
        or os.environ.get("PRIMERCAST_EMAIL_SENDER", "").strip()
    password = str(params.get("EMAIL_PASSWORD", "")).strip() \
        or os.environ.get("PRIMERCAST_EMAIL_PASSWORD", "").strip()
    return sender, password


def _smtp_config(params: dict) -> tuple[str, int, str]:
    """(host, port, login) of the SMTP server for report emails.

    params.txt ``SMTP_HOST`` / ``SMTP_PORT`` / ``SMTP_USER`` win; otherwise
    ``PRIMERCAST_SMTP_HOST`` / ``PRIMERCAST_SMTP_PORT`` / ``PRIMERCAST_SMTP_USER``.
    Defaults to Gmail. An empty login means "log in as the sender" (Gmail);
    relays have their own SMTP login (SendGrid, smtp.sendgrid.net:587: ``apikey``,
    with the API key as the password).
    """
    def get(key: str) -> str:
        return str(params.get(key, "")).strip() \
            or os.environ.get(f"PRIMERCAST_{key}", "").strip()

    host = get("SMTP_HOST") or "smtp.gmail.com"
    port = int(get("SMTP_PORT") or 465)
    return host, port, get("SMTP_USER")


def _send_email(
    sender: str,
    password: str,
    recipients: list[str],
    subject: str,
    body: str,
    attachments: list[Path] | None = None,
    smtp: tuple[str, int, str] | None = None,
) -> bool:
    """Send email over SMTP with optional attachments.

    ``smtp`` is ``(host, port, login)`` (see ``_smtp_config``; defaults to the
    environment). Port 465 uses implicit TLS, any other port STARTTLS.
    """
    host, port, login = smtp or _smtp_config({})
    msg = EmailMessage()
    msg["From"] = sender
    msg["To"] = ", ".join(recipients)
    msg["Subject"] = subject
    if host.lower().endswith("sendgrid.net"):
        # SendGrid rewrites links for click tracking, which would route the
        # private manage links through its redirect server.
        msg["X-SMTPAPI"] = json.dumps({"filters": {
            "clicktrack": {"settings": {"enable": 0}},
            "opentrack": {"settings": {"enable": 0}},
        }})
    msg.set_content(body)

    if attachments:
        for path in attachments:
            with open(path, "rb") as f:
                data = f.read()
            msg.add_attachment(
                data,
                maintype="application",
                subtype="vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                filename=path.name,
            )

    try:
        if port == 465:
            server = smtplib.SMTP_SSL(host, port, timeout=60)
        else:
            server = smtplib.SMTP(host, port, timeout=60)
        with server:
            if port != 465:
                server.starttls()
            server.login(login or sender, password)
            server.send_message(msg)
        print(f"Email sent to {', '.join(recipients)}")
        return True
    except Exception as e:
        print(f"Error sending email: {e}", file=sys.stderr)
        return False


_CRON_SCHEDULES = {
    "biweekly": ("0 0 1,15 * *", "1st and 15th of every month"),
    "monthly": ("0 0 1 * *", "1st of every month"),
    "quarterly": ("0 0 1 1,4,7,10 *", "1st of Jan, Apr, Jul, Oct"),
}


def _install_cron(work_dir: Path, params_file: Path, schedule_email: str,
                  frequency: str = "monthly"):
    """Install a cron job for adapt monitor."""
    # Build the command to run
    adapt_path = shutil.which("adapt")
    if not adapt_path:
        print("Error: 'adapt' not found in PATH. Install the package first.", file=sys.stderr)
        sys.exit(1)

    cmd = (
        f"cd {shlex.quote(str(work_dir.resolve()))} && {_cron_env(adapt_path)}"
        f"{shlex.quote(adapt_path)} monitor --params {shlex.quote(str(params_file.resolve()))} "
        f"--workdir {shlex.quote(str(work_dir.resolve()))}"
    )
    if schedule_email:
        cmd += f" --email {schedule_email}"

    schedule, description = _CRON_SCHEDULES.get(frequency, _CRON_SCHEDULES["monthly"])
    cron_line = f"{schedule} {cmd}  # adapt-monitor"

    if _set_cron_line("adapt-monitor", cron_line):
        print(f"Cron job installed ({description} at midnight)")
        print(f"  {cron_line}")
    else:
        print("Error installing cron job", file=sys.stderr)
        sys.exit(1)


def _cron_env(adapt_path: str) -> str:
    """``PATH=... `` prefix for a cron command.

    cron runs jobs with a bare PATH (/usr/bin:/bin), so the conda env's tools
    (snakemake, bowtie2, sam2pairwise, gget, ...) would not be found. Put the
    env's bin dir -- where ``adapt`` and this Python live -- first.
    """
    dirs = list(dict.fromkeys([str(Path(adapt_path).resolve().parent),
                               str(Path(adapt_path).parent),
                               str(Path(sys.executable).parent),
                               "/usr/local/bin", "/usr/bin", "/bin"]))
    return f"PATH={shlex.quote(os.pathsep.join(dirs))} "


def _set_cron_line(tag: str, line: str | None) -> bool:
    """Replace the crontab line containing ``# <tag>`` with ``line`` (None removes it).

    Returns False if crontab is unavailable or the update failed.
    """
    try:
        result = subprocess.run(["crontab", "-l"], capture_output=True, text=True)
        existing = result.stdout if result.returncode == 0 else ""
        lines = [l for l in existing.strip().split("\n") if l and f"# {tag}" not in l]
        if line:
            lines.append(line)
        new_cron = "\n".join(lines) + "\n" if lines else ""
        return subprocess.run(["crontab", "-"], input=new_cron, text=True).returncode == 0
    except FileNotFoundError:
        return False


def _uninstall_cron():
    """Remove the adapt monitor cron job."""
    if _set_cron_line("adapt-monitor", None):
        print("Cron job removed.")
    else:
        print("crontab not available.")


def _install_dispatch_cron(store_dir: Path, email_params: Path | None = None) -> bool:
    """Install a daily cron line running ``adapt monitor-dispatch`` (local GUI schedules).

    On Cloud Run, Cloud Scheduler triggers the dispatcher job instead. ``email_params``
    is the params.txt holding the email/SMTP settings: cron does not see the GUI's
    environment, so the dispatcher reads them from there (see --email-params).
    """
    # The adapt of this environment first: an earlier one on PATH (e.g. a base conda
    # env's, left from an older install) may not even import this package.
    sibling = Path(sys.executable).parent / "adapt"
    adapt_path = str(sibling) if sibling.exists() else shutil.which("adapt")
    if not adapt_path:
        return False
    store = shlex.quote(str(store_dir.resolve()))
    log = shlex.quote(str(store_dir.resolve() / "dispatch.log"))
    cmd = f"{_cron_env(adapt_path)}{shlex.quote(adapt_path)} monitor-dispatch --store-dir {store}"
    if email_params is not None:
        cmd += f" --email-params {shlex.quote(str(Path(email_params).resolve()))}"
    line = f"0 0 * * * {cmd} >> {log} 2>&1  # primercast-monitor-dispatch"
    return _set_cron_line("primercast-monitor-dispatch", line)


# params.txt keys a dispatcher passes on to its monitor runs (as PRIMERCAST_<key>).
_EMAIL_PARAM_KEYS = ("EMAIL_SENDER", "EMAIL_PASSWORD", "SMTP_HOST", "SMTP_PORT", "SMTP_USER")


def _load_email_env(params_file: Path) -> list[str]:
    """Export ``params_file``'s email/SMTP settings as PRIMERCAST_* env defaults.

    Variables already set win. Returns the keys that were set. A missing file is
    not an error (email simply stays unconfigured, as on a fresh checkout).
    """
    if not params_file.exists():
        return []
    params = parse_params(params_file)
    loaded = []
    for key in _EMAIL_PARAM_KEYS:
        value = str(params.get(key, "")).strip()
        env_key = f"PRIMERCAST_{key}"
        if value and not os.environ.get(env_key, "").strip():
            os.environ[env_key] = value
            loaded.append(env_key)
    return loaded


def cmd_monitor(args):
    """Run the monitoring pipeline: fetch → evaluate → email alert."""
    if args.unschedule:
        _uninstall_cron()
        return

    if args.schedule:
        _install_cron(
            work_dir=Path(args.workdir),
            params_file=Path(args.params),
            schedule_email=args.email,
        )
        return

    # --- Main monitor flow ---
    params_file = Path(args.params)
    if not params_file.exists():
        print(f"Error: params file '{params_file}' not found.", file=sys.stderr)
        sys.exit(1)

    params = parse_params(params_file)
    base_dir = Path(args.workdir)
    date_str = datetime.now().strftime("%Y%m%d")
    cores = args.cores

    # Email config
    email_sender, email_password = _email_config(params)
    recipients = args.email or str(params.get("EMAIL_RECIPIENTS", ""))
    email_recipients = [e.strip() for e in recipients.split(",") if e.strip()]

    if args.skip_fetch:
        # --skip-fetch: reuse existing date directory, skip spreadsheet/fetch entirely
        runid = args.runid
        if not runid:
            print("Error: --runid is required with --skip-fetch.", file=sys.stderr)
            sys.exit(1)
        work_dir = base_dir / runid
        date_dir = work_dir / date_str
        if not date_dir.exists():
            print(f"Error: date directory '{date_dir}' not found.", file=sys.stderr)
            sys.exit(1)

        print(f"Run ID: {runid}")
        print(f"Skipping fetch (--skip-fetch). Using existing files in {date_dir}")

        # Discover targets from existing _new.fa files
        fetch_results = {}
        for new_fa in sorted(date_dir.glob("*_new.fa")):
            target_name = new_fa.name.removesuffix("_new.fa")
            meta = date_dir / f"{target_name}_metadata.csv"
            with open(new_fa) as f:
                new_acc = {l[1:].strip().split()[0] for l in f if l.startswith(">")}
            fetch_results[target_name] = {
                "target_name": target_name,
                "status": "success",
                "new_fasta_path": new_fa,
                "metadata_path": meta if meta.exists() else None,
                "new_accessions": new_acc,
                "total_count": len(new_acc),
                "new_count": len(new_acc),
            }
            print(f"  {target_name}: {new_fa.name} ({len(new_acc)} seqs)")

        if not fetch_results:
            print("No *_new.fa files found in date directory.")
            return

        target_groups = {t: [] for t in fetch_results}
    else:
        # Normal flow: download spreadsheet (or read --csv) and fetch
        if args.csv:
            if not args.runid:
                print("Error: --runid is required with --csv.", file=sys.stderr)
                sys.exit(1)
            spreadsheet_id = ""
            csv_text = Path(args.csv).read_text(encoding="utf-8")
        else:
            spreadsheet_url = args.url or str(params.get("SPREADSHEET_URL", "")).strip()
            if not spreadsheet_url:
                print("Error: no spreadsheet URL.", file=sys.stderr)
                sys.exit(1)

            spreadsheet_id = _extract_spreadsheet_id(spreadsheet_url)
            print(f"Downloading spreadsheet...")
            csv_text = _download_spreadsheet_csv(spreadsheet_id)
        _, data_rows = _load_spreadsheet(csv_text)

        # Filter by query IDs if specified
        if args.query_ids:
            query_ids = {q.strip() for q in args.query_ids}
            data_rows = [r for r in data_rows if str(r.get("query_id", "")).strip() in query_ids]

        if not data_rows:
            print(_empty_sheet_message(csv_text) if not args.query_ids
                  else "No rows match the given query IDs.")
            return

        # Resolve run ID: explicit > derived from spreadsheet name
        runid = args.runid or spreadsheet_id[:8]
        work_dir = base_dir / runid
        work_dir.mkdir(parents=True, exist_ok=True)
        print(f"Run ID: {runid}")

        # Create date directory for this run's outputs
        date_dir = work_dir / date_str
        date_dir.mkdir(parents=True, exist_ok=True)

        # Save spreadsheet snapshot
        csv_path = date_dir / "mastersheet.csv"
        csv_path.write_text(csv_text, encoding="utf-8")

        # Group rows by target name
        target_groups: dict[str, list[dict]] = {}
        for row in data_rows:
            name = _make_target_name(row)
            target_groups.setdefault(name, []).append(row)

        print(f"Monitoring {len(target_groups)} target(s): {', '.join(target_groups.keys())}")

        if not args.dry_run and not shutil.which("gget"):
            print("Error: 'gget' not installed.", file=sys.stderr)
            sys.exit(1)

        fetch_results = _monitor_fetch(data_rows, work_dir, date_dir, date_str, args.dry_run)

        if args.dry_run:
            print("\nDry-run complete.")
            return

    # Step 2: Build pset.fa and evaluate for each target with new sequences
    email_body_parts = []
    email_body_parts.append(f"PrimerCast Monitor Report — {date_str}\n{'='*50}\n")

    all_xlsx: list[Path] = []
    n_warnings = 0
    problems: list[str] = []  # targets that failed, for the exit code and summary

    for target_name, rows in target_groups.items():
        result = fetch_results.get(target_name, {})
        status = result.get("status")

        email_body_parts.append(f"\n== {target_name} ==")

        if status == "no_output":
            email_body_parts.append(
                "No sequences matched the fetch settings. Check the TaxID and "
                "filters (dates, host, location, length).\n"
            )
            problems.append(f"{target_name} (no sequences matched)")
            continue
        if status != "success":
            email_body_parts.append(f"Fetch failed (status: {status})\n")
            problems.append(f"{target_name} (fetch failed)")
            continue

        if result["new_count"] == 0 and result["total_count"] == 0:
            # Repeat run where NCBI released nothing in the fetch window.
            email_body_parts.append("No new sequences since the last check.\n")
            continue

        new_count = result["new_count"]
        total_count = result["total_count"]
        new_acc = result["new_accessions"]
        revised_acc = result.get("revised_accessions") or set()
        metadata_path = result.get("metadata_path")

        headline = f"{new_count} new sequence(s) detected ({total_count} total)"
        if revised_acc:
            headline += f", plus {len(revised_acc)} revised"
        email_body_parts.append(headline + "\n")

        email_body_parts.append(_get_new_seq_table(new_acc, metadata_path))

        # Revisions are kept apart from discoveries. Pathoplexus re-ingests its
        # whole archive from time to time, which bumps hundreds of versions at
        # once; folded into the headline that is indistinguishable from an
        # outbreak. They are still re-evaluated below.
        if revised_acc:
            email_body_parts.append(
                "\nRevised (re-deposited under a new version, re-evaluated below):\n"
                + _get_new_seq_table(revised_acc, metadata_path))

        email_body_parts.append(_data_use_notice(new_acc | revised_acc, metadata_path))

        if new_count == 0 and not revised_acc:
            continue

        # Determine target FASTA for evaluate
        target_fasta = result.get("new_fasta_path")
        if not target_fasta:
            continue

        # Use existing pset.fa or build from spreadsheet rows
        pset_fa = date_dir / f"{target_name}_pset.fa"

        if not pset_fa.exists():
            primer_rows = [
                r for r in rows
                if not _is_empty(r.get("Forward")) and not _is_empty(r.get("Reverse"))
            ]

            if not primer_rows:
                email_body_parts.append("No primer sequences — skipping evaluate.\n")
                continue

            pair_ids = _build_pset_fa(primer_rows, pset_fa)
            print(f"\n  Built pset.fa with {len(pair_ids)} primer set(s): {', '.join(pair_ids)}")
        else:
            print(f"\n  Using existing {pset_fa.name}")

        # Run evaluate
        eval_dir, eval_warnings = _monitor_evaluate(
            target_name=target_name,
            target_fasta=target_fasta,
            pset_fa=pset_fa,
            params_file=params_file,
            date_dir=date_dir,
            cores=cores,
            reuse=args.skip_fetch,
        )

        if eval_dir:
            # Move Excel files to date_dir with {target}_{primer} naming
            xlsx_files = sorted(eval_dir.rglob("*.xlsx"))
            for xlsx in xlsx_files:
                dest = date_dir / f"{target_name}_{xlsx.name}"
                shutil.move(str(xlsx), str(dest))
                all_xlsx.append(dest)

            # TODO: re-enable cleanup after debugging
            # shutil.rmtree(eval_dir, ignore_errors=True)

            email_body_parts.append("Evaluation results:")
            for xlsx in all_xlsx[-len(xlsx_files):]:
                email_body_parts.append(f"\n  --- {xlsx.stem} ---")
                summary_text = _read_excel_summary(xlsx)
                email_body_parts.append(summary_text)
        else:
            email_body_parts.append(EVALUATE_FAILED_NOTE)
            problems.append(f"{target_name} (evaluate failed)")
            if not args.skip_fetch:  # --skip-fetch reuses an earlier run's history
                _forget_unevaluated(date_dir, target_name)
        if eval_warnings:
            n_warnings += len(eval_warnings)
            email_body_parts.append("\nWarnings:")
            email_body_parts.extend(f"  - {m}" for m in eval_warnings)

    # Step 3: Send email
    if args.manage_url:
        email_body_parts.append(f"\n{'-'*50}\nManage or stop this monitor: {args.manage_url}")
    email_body = "\n".join(email_body_parts)

    if email_sender and email_password and email_recipients:
        subject = f"[PrimerCast Monitor] {date_str} — {len(target_groups)} target(s)"
        _send_email(
            sender=email_sender,
            password=email_password,
            recipients=email_recipients,
            subject=subject,
            body=email_body,
            attachments=all_xlsx if all_xlsx else None,
            smtp=_smtp_config(params),
        )
    else:
        if not email_sender:
            print("\nEmail not configured (set EMAIL_SENDER, EMAIL_PASSWORD, "
                  "EMAIL_RECIPIENTS in params.txt, or PRIMERCAST_EMAIL_SENDER / "
                  "PRIMERCAST_EMAIL_PASSWORD)")

    if n_warnings:
        print(f"\nMonitor finished with {n_warnings} warning(s); review them "
              f"before using the results.")
    elif not problems:
        print("\nMonitor complete.")

    if problems:
        from primercast.monitor_schedule import PARTIAL_EXIT_CODE
        # The dispatcher reads this line into the schedule's history.
        print(f"\nTargets with problems: {', '.join(problems)}")
        sys.exit(PARTIAL_EXIT_CODE)


def cmd_monitor_dispatch(args):
    """Run every due monitor schedule from the schedule store (see monitor_schedule)."""
    from primercast import monitor_schedule

    if args.email_params:
        _load_email_env(Path(args.email_params))
    store = monitor_schedule.get_store(Path(args.store_dir))
    results = monitor_schedule.dispatch(
        store,
        cores=args.cores,
        purge_after_days=args.purge_after_days,
        dry_run=args.dry_run,
        schedule_id=args.schedule_id,
    )
    failed = [r for r in results if not r.ok]
    print(f"\nDispatch finished: {len(results) - len(failed)} ok, {len(failed)} failed.")
    if failed:
        sys.exit(1)


def main():
    """Main entry point for the adapt CLI."""
    parser = argparse.ArgumentParser(
        prog="adapt",
        description="PrimerCast PCR primer design pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Singleplex design
  adapt design --params params.txt

  # Design with probes
  adapt design --params params.txt --probe

  # Multiplex design with probes
  adapt design --params params.txt --multiplex --probe

  # Evaluate primer sequences
  adapt evaluate --params params.txt --for ATCGATCG --rev GCTAGCTA

  # Evaluate from primer set file
  adapt evaluate --params params.txt --pset my_primers.fa

  # Custom run ID and core count
  adapt design --params params.txt --runid my_experiment --cores 8

  # Fetch virus sequences from NCBI
  adapt fetch --params params.txt

  # Fetch specific queries only
  adapt fetch --params params.txt --query-ids 1 2 3

  # Fetch with explicit spreadsheet URL
  adapt fetch --url 'https://docs.google.com/spreadsheets/d/...' --outdir target_seqs/original

  # Monitor: fetch new sequences, evaluate, send email
  adapt monitor --params params.txt

  # Monitor dry-run
  adapt monitor --params params.txt --dry-run

  # Install monthly cron job
  adapt monitor --params params.txt --schedule --email user@gmail.com

  # Remove cron job
  adapt monitor --unschedule

  # Run all due scheduled monitors (Cloud Run Job / daily cron)
  adapt monitor-dispatch
""",
    )
    parser.add_argument("--version", action="version", version="%(prog)s 0.1.0")

    subparsers = parser.add_subparsers(
        dest="command",
        title="commands",
        metavar="<command>",
    )

    # --- design subcommand ---
    p_design = subparsers.add_parser(
        "design",
        help="Design primers for target sequences",
        description="Run the full primer design pipeline.",
    )
    p_design.add_argument("--params", default="params.txt", help="Parameters file (default: params.txt)")
    p_design.add_argument("--probe", action="store_true", help="Enable probe design")
    p_design.add_argument("--multiplex", action="store_true", help="Enable multiplex mode")
    p_design.add_argument("--runid", help="Run ID for output directory (default: timestamp)")
    p_design.add_argument("--cores", type=int, default=available_cores(), help="Number of cores (default: all)")
    p_design.add_argument("--dry-run", action="store_true", help="Show what would be done without executing")
    p_design.set_defaults(func=cmd_design)

    # --- evaluate subcommand ---
    p_eval = subparsers.add_parser(
        "evaluate",
        help="Evaluate existing primer sequences",
        description="Evaluate user-provided primer sequences against targets.",
    )
    p_eval.add_argument("--params", default="params.txt", help="Parameters file (default: params.txt)")
    p_eval.add_argument("--runid", help="Run ID for output directory (default: timestamp)")
    p_eval.add_argument("--cores", type=int, default=available_cores(), help="Number of cores (default: all)")
    p_eval.add_argument("--dry-run", action="store_true", help="Show what would be done without executing")

    # Primer input: either --pset or --for/--rev/--pro
    eval_pset = p_eval.add_argument_group(
        "option 1: primer set file",
    )
    eval_pset.add_argument("--pset", help="FASTA file with primer set (*_for and *_rev entries)")

    eval_seq = p_eval.add_argument_group(
        "option 2: individual primer sequences",
    )
    eval_seq.add_argument("--for", dest="forward", help="Forward primer sequence")
    eval_seq.add_argument("--rev", dest="reverse", help="Reverse primer sequence")
    eval_seq.add_argument("--pro", dest="probe", help="Probe sequence (optional)")

    p_eval.set_defaults(func=cmd_evaluate)

    # --- fetch subcommand ---
    p_fetch = subparsers.add_parser(
        "fetch",
        help="Fetch virus sequences from NCBI via gget",
        description="Download virus sequences from NCBI using gget virus, "
                    "configured by a Google Sheets spreadsheet.",
    )
    p_fetch.add_argument("--params", default="params.txt", help="Parameters file (default: params.txt)")
    p_fetch.add_argument("--url", help="Google Sheets URL (overrides SPREADSHEET_URL in params.txt)")
    p_fetch.add_argument("--query-ids", nargs="+", dest="query_ids",
                         help="Query IDs to fetch (default: all, or QUERY_IDS from params.txt)")
    p_fetch.add_argument("--outdir", default="target_seqs/original",
                         help="Output directory for FASTA files (default: target_seqs/original)")
    p_fetch.add_argument("--dry-run", action="store_true", help="Show commands without executing")
    p_fetch.set_defaults(func=cmd_fetch)

    # --- monitor subcommand ---
    p_monitor = subparsers.add_parser(
        "monitor",
        help="Monitor primer performance against new sequences",
        description="Periodically fetch new virus sequences, evaluate primers, "
                    "and send email alerts with results.",
    )
    p_monitor.add_argument("--params", default="params.txt", help="Parameters file (default: params.txt)")
    p_monitor.add_argument("--url", help="Google Sheets URL (overrides SPREADSHEET_URL in params.txt)")
    p_monitor.add_argument("--query-ids", nargs="+", dest="query_ids",
                           help="Query IDs to monitor (default: all)")
    p_monitor.add_argument("--workdir", default="monitor",
                           help="Working directory for monitor data (default: monitor/)")
    p_monitor.add_argument("--runid", help="Run ID to group results (default: derived from spreadsheet name)")
    p_monitor.add_argument("--csv", help="Local spreadsheet CSV to use instead of downloading "
                                         "(requires --runid)")
    p_monitor.add_argument("--email", help="Recipient email(s), comma-separated "
                                           "(overrides EMAIL_RECIPIENTS in params.txt)")
    p_monitor.add_argument("--manage-url", dest="manage_url",
                           help="Link appended to the report email for managing the schedule")
    p_monitor.add_argument("--cores", type=int, default=available_cores(),
                           help="Number of cores (default: all)")
    p_monitor.add_argument("--skip-fetch", action="store_true",
                           help="Skip fetch step and use existing files in date directory")
    p_monitor.add_argument("--dry-run", action="store_true", help="Show what would be done")
    p_monitor.add_argument("--schedule", action="store_true",
                           help="Install monthly cron job")
    p_monitor.add_argument("--unschedule", action="store_true",
                           help="Remove monthly cron job")
    p_monitor.set_defaults(func=cmd_monitor)

    # --- monitor-dispatch subcommand ---
    p_dispatch = subparsers.add_parser(
        "monitor-dispatch",
        help="Run all due scheduled monitors",
        description="Run every due monitor schedule from the schedule store: the GCS "
                    "bucket in PRIMERCAST_MONITOR_BUCKET, or --store-dir locally. "
                    "Run daily (Cloud Scheduler on Cloud Run, cron locally).",
    )
    p_dispatch.add_argument("--store-dir", default="monitor_schedules",
                            help="Local schedule store when PRIMERCAST_MONITOR_BUCKET is "
                                 "unset (default: monitor_schedules/)")
    p_dispatch.add_argument("--cores", type=int, default=available_cores(),
                            help="Number of cores (default: all)")
    p_dispatch.add_argument("--purge-after-days", type=int, default=90,
                            help="Delete data of schedules stopped this many days ago "
                                 "(default: 90)")
    p_dispatch.add_argument("--email-params", default=None,
                            help="params.txt to read EMAIL_SENDER / EMAIL_PASSWORD / SMTP_* "
                                 "from when they are not in the environment (the local "
                                 "GUI's cron line passes its params.txt)")
    p_dispatch.add_argument("--dry-run", action="store_true", help="List due schedules only")
    p_dispatch.add_argument("--schedule-id", default=None,
                            help="Run only this schedule, now, even if not due (a new "
                                 "schedule's first run); skips the purge")
    p_dispatch.set_defaults(func=cmd_monitor_dispatch)

    args = parser.parse_args()

    if args.command is None:
        parser.print_help()
        sys.exit(1)

    # Validate evaluate primer input: --pset or --for/--rev (not both, not neither)
    if args.command == "evaluate":
        has_pset = args.pset is not None
        has_seq = args.forward is not None
        if has_pset and has_seq:
            p_eval.error("use either --pset or --for/--rev, not both")
        if not has_pset and not has_seq:
            p_eval.error("provide either --pset or --for/--rev")
        if has_seq and not args.reverse:
            p_eval.error("--for requires --rev")

    args.func(args)


if __name__ == "__main__":
    main()
